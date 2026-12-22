#include "case_state.h"
#include "parallel/parallel.h"
#include "babelsim/application.h"
#include "internal/backend_session.h"
#include "io/performance_writer.h"
#include "io/solver_arguments.h"

#include <mpi.h>

#include <chrono>
#include <cstring>
#include <set>
#include <stdexcept>
#include <string>

namespace babelsim {

const SolverRegistration*& SolverRegistration::first() noexcept {
    // 函数内的零初始化头指针不依赖跨翻译单元的构造顺序。
    static const SolverRegistration* head = nullptr;
    return head;
}

SolverRegistration::SolverRegistration(const char* name, SolverResult (*run)(Case&),
                                       const ModuleDescription* description) noexcept
    : m_name(name), m_run(run), m_description(description), m_next(first()) {
    first() = this;
}

SolverRegistration::SolverRegistration(const ModuleDescription& description,
                                       SolverResult (*run)(Case&)) noexcept
    : SolverRegistration(description.name.c_str(), run, &description) {}

SolverRegistration::~SolverRegistration() noexcept {
    // 既支持正常静态析构，也避免临时注册对象离开作用域后留下悬空描述项。
    const SolverRegistration** link = &first();
    while (*link != nullptr && *link != this)
        link = &(*link)->m_next;
    if (*link != nullptr)
        *link = m_next;
}

} // namespace babelsim

int babelsim::runApplication(int argc, char* argv[], ApplicationErrorHandler onError) {
    int initialized = 0;
    int finalized = 0;
    if (MPI_Initialized(&initialized) != MPI_SUCCESS || MPI_Finalized(&finalized) != MPI_SUCCESS ||
        finalized) {
        if (onError)
            onError("invalid MPI application lifecycle");
        return 1;
    }
    const bool owns_mpi = initialized == 0;
    const auto mpi_start = std::chrono::steady_clock::now();
    const int init_status = owns_mpi ? MPI_Init(&argc, &argv) : MPI_SUCCESS;
    if (init_status != MPI_SUCCESS) {
        if (onError)
            onError("MPI_Init failed");
        return 1;
    }
    const auto application_start = std::chrono::steady_clock::now();
    const double mpi_init_seconds =
        std::chrono::duration<double>(application_start - mpi_start).count();
    int status = 1;
    try {
        const auto arguments = io::parseSolverArguments(argc, argv);
        const SolverRegistration* solvers = SolverRegistration::first();
        if (solvers == nullptr)
            throw std::invalid_argument("no registered solvers");
        for (const auto* entry = solvers; entry != nullptr; entry = entry->m_next) {
            if (entry->m_name == nullptr || entry->m_run == nullptr)
                throw std::invalid_argument("invalid solver registration");
            if (entry->m_name[0] == '\0')
                throw std::invalid_argument("empty solver name");
            if (entry->m_description) {
                validateModuleDescription(*entry->m_description);
                if (entry->m_name != entry->m_description->name)
                    throw std::invalid_argument(
                        "solver registration and description names differ: " +
                        std::string(entry->m_name));
            }
            for (const auto* previous = solvers; previous != entry; previous = previous->m_next)
                if (std::strcmp(previous->m_name, entry->m_name) == 0)
                    throw std::invalid_argument("duplicate solver registration: " +
                                                std::string(entry->m_name));
        }
        if (arguments.list || !arguments.describe.empty() || !arguments.case_template.empty()) {
            const auto models = registeredModuleDescriptions();
            std::set<std::string> moduleNames;
            for (const auto* entry = solvers; entry; entry = entry->m_next)
                moduleNames.insert(entry->m_name);
            for (const auto* description : models)
                if (!moduleNames.insert(description->name).second)
                    throw std::invalid_argument("duplicate module registration: " +
                                                description->name);
            const auto parallel = ParallelContext::world();
            if (arguments.list) {
                if (parallel.rank == 0) {
                    std::vector<ModuleListing> modules;
                    for (const auto* entry = solvers; entry; entry = entry->m_next)
                        modules.push_back({entry->m_name, true, entry->m_description != nullptr});
                    for (const auto* description : models)
                        modules.push_back({description->name, false, true});
                    writeModuleList(modules);
                }
            } else {
                const std::string name =
                    arguments.describe.empty() ? arguments.case_template : arguments.describe;
                const ModuleDescription* description = nullptr;
                for (const auto* entry = solvers; entry; entry = entry->m_next)
                    if (name == entry->m_name)
                        description = entry->m_description;
                if (!description)
                    for (const auto* model : models)
                        if (model->name == name)
                            description = model;
                if (!description)
                    throw std::invalid_argument("no description registered for module: " + name);
                if (parallel.rank == 0) {
                    if (!arguments.case_template.empty())
                        writeCaseTemplate(*description, arguments.output_directory);
                    else
                        writeModuleDescription(*description, arguments.format == "json"
                                                                 ? ModuleOutputFormat::Json
                                                                 : ModuleOutputFormat::Markdown);
                }
                parallel.barrier();
            }
            status = 0;
        } else {
            const auto case_start = std::chrono::steady_clock::now();
            Case problem(arguments.case_directory, arguments.run_name);
            const double case_setup_seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - case_start)
                    .count();
            const SolverRegistration* selected = solvers;
            while (selected != nullptr && problem.solver() != selected->m_name)
                selected = selected->m_next;
            if (selected == nullptr)
                throw std::invalid_argument("unknown BabelSim solver: " + problem.solver());
            if (selected->m_description)
                problem.prepareSolver(*selected->m_description);
            const auto solver_start = std::chrono::steady_clock::now();
            problem.m_implementation->checking = arguments.check;
            problem.m_implementation->show_config = arguments.show_config;
            SolverResult result;
            try {
                result = selected->m_run(problem);
                if (arguments.check)
                    throw std::logic_error("solver did not call finalizeInitialization()");
            } catch (const InitializationChecked&) {
                if (!arguments.check) throw;
                result = SolverResult::completed();
            }
            const double solver_seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - solver_start)
                    .count();
            if (!arguments.performance_directory.empty()) {
                const double application_seconds =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                                  application_start)
                        .count();
                const io::PerformanceReport report{
                    result.status,         problem.mesh().partitionInfo(),
                    problem.performance(), problem.localPerformance(),
                    mpi_init_seconds,      case_setup_seconds,
                    solver_seconds,        application_seconds};
                io::writePerformance(arguments.performance_directory, ParallelContext::world(),
                                     report);
            }
            // Keep the established CLI contract: both nonconvergence and numerical
            // failure are exit 2; configuration/application errors remain exit 1.
            status =
                ParallelContext::world().maximum(result.status == SolveStatus::Converged ? 0 : 2);
        }
    } catch (const std::exception& error) {
        if (onError)
            onError(error.what());
        // 单个 rank 的 I/O 失败不能让其他 rank 阻塞在后续 halo 交换或集体通信；
        // 正常的不收敛通过状态码 2 返回。
        const int abort_status = MPI_Abort(MPI_COMM_WORLD, 1);
        if (abort_status != MPI_SUCCESS) {
            if (onError)
                onError("MPI_Abort failed");
        }
        return 1;
    }
    // Finalize 不再放在可能抛异常的 try 块内；避免 finalize 失败后异常路径
    // 再次调用 MPI_Comm_rank/MPI_Abort，违反 MPI 生命周期。
    try {
        detail::finalizeBackendSession();
    } catch (const std::exception& error) {
        if (onError)
            onError(error.what());
        return 1;
    }
    const int finalize_status = owns_mpi ? MPI_Finalize() : MPI_SUCCESS;
    if (finalize_status != MPI_SUCCESS) {
        if (onError)
            onError("MPI_Finalize failed");
        return 1;
    }
    return status;
}
