#include "case_state.h"
#include "parallel/parallel.h"
#include "babelsim/application.h"
#include "internal/backend_session.h"
#include "io/performance_writer.h"
#include "io/solver_arguments.h"
#include "io/catalog.h"

#include <mpi.h>

#include <chrono>
#include <map>
#include <stdexcept>
#include <string>

namespace babelsim {

const ModuleRegistration*& ModuleRegistration::first() noexcept {
    // 函数内的零初始化头指针不依赖跨翻译单元的构造顺序。
    static const ModuleRegistration* head = nullptr;
    return head;
}

ModuleRegistration::ModuleRegistration(const char* name, Runner run, const char* summary,
                                       bool solver) noexcept
    : m_name(name), m_run(run), m_summary(summary), m_solver(solver), m_next(first()) {
    first() = this;
}

ModuleRegistration::~ModuleRegistration() noexcept {
    // 既支持正常静态析构，也避免临时注册对象离开作用域后留下悬空描述项。
    const ModuleRegistration** link = &first();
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
        std::map<std::string, const ModuleRegistration*> modules;
        bool hasSolver = false;
        for (auto* entry = ModuleRegistration::first(); entry; entry = entry->m_next) {
            if (!entry->m_name || (entry->m_solver && !entry->m_run))
                throw std::invalid_argument("invalid solver registration");
            if (!entry->m_name[0])
                throw std::invalid_argument("empty solver name");
            if (!modules.emplace(entry->m_name, entry).second)
                throw std::invalid_argument("duplicate solver registration or model name: " +
                                            std::string(entry->m_name));
            hasSolver |= entry->m_solver;
        }
        if (!hasSolver)
            throw std::invalid_argument("no registered solvers");
        if (arguments.list || !arguments.describe.empty() || !arguments.case_template.empty()) {
            const auto parallel = ParallelContext::world();
            if (parallel.rank == 0) {
                for (const auto& [name, entry] : modules) {
                    if (arguments.list)
                        io::listModule(name, entry->m_solver);
                }
                if (!arguments.list) {
                    const auto& name = arguments.describe.empty() ? arguments.case_template : arguments.describe;
                    const auto it = modules.find(name);
                    if (it == modules.end())
                        throw std::invalid_argument("unknown module: " + name);
                    const auto& entry = *it->second;
                    if (!arguments.describe.empty())
                        io::describeModule(name, entry.m_solver, entry.m_summary, arguments.format == "json");
                    else if (entry.m_solver)
                        io::writeCaseTemplate(name, arguments.output_directory);
                    else
                        throw std::invalid_argument("a case template requires a solver: " + name);
                }
            }
            parallel.barrier();
            status = 0;
        } else {
            const auto case_start = std::chrono::steady_clock::now();
            Case problem(arguments.case_directory, arguments.run_name);
            const double case_setup_seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - case_start)
                    .count();
            const auto selected = modules.find(problem.solver());
            if (selected == modules.end() || !selected->second->m_solver)
                throw std::invalid_argument("unknown BabelSim solver: " + problem.solver());
            const auto solver_start = std::chrono::steady_clock::now();
            problem.m_implementation->checking = arguments.check;
            problem.m_implementation->show_config = arguments.show_config;
            SolverResult result;
            try {
                result = selected->second->m_run(problem);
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
