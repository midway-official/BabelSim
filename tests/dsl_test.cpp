#include "../src/physics/heat/description.h"
#include "babelsim/case.h"
#include "babelsim/result_reader.h"
#include "babelsim/solver.h"
#include "internal/field_access.h"
#include "runtime/runtime.h"
#include "test_util.h"

#include <chrono>
#include <fstream>
#include <iostream>

using namespace babelsim;

namespace {
template<class F, class=void> struct CanDiv : std::false_type {};
template<class F> struct CanDiv<F, std::void_t<decltype(math::div(std::declval<const F&>()))>> : std::true_type {};
static_assert(!CanDiv<CellScalarField>::value && CanDiv<FaceScalarField>::value);

void checkTimeAndMath() {
    const auto mesh=makeHexBox({2,1,1},{0,0,0},{2,2,3});
    RuntimeControl controls;
    controls.time={0,.25,.1};
    controls.methods.time=TimeMethod::BDF2;
    auto runtime=RunTime::forMesh(mesh,controls);
    CellScalarField rho(mesh,"rho",2),temperature(mesh,"T",3);
    auto hRho=time::history(rho);
    auto hT=time::history(temperature);
    auto eq=testEquation(temperature);
    auto snapshot=temperature.snapshot();
    for (double dt:{.1,.1,.05}) {
        hRho.save(rho,dt);
        hT.save(temperature,dt);
        rho.fill(math::min(rho)+1);
        eq.reset();
        eq.conservativeDdt(rho,hRho,hT);
        equ::source(eq,0);
        require(eq.solve().converged(), "conservative time solve failed");
        require(near(math::volumeAverage(rho*temperature),6),"d(rho*T)/dt did not conserve rho*T");
    }
    require(near(math::volumeIntegral(snapshot),36),"snapshot or volume weights changed");
    require(near(math::max(math::clamp(snapshot,1.,2.)),2),"clamp failed");
    eq.reset();
    eq.source(2);
    require(near(math::sum(eq.rhs()),24),"physical source needs volume");
    eq.addIntegratedRhs(snapshot);
    require(near(math::sum(eq.rhs()),30),"integrated RHS must not be volume weighted");
    CellVectorField velocity(mesh,"U",{2,0,0});
    const auto ops=math::with(OperatorOptions{});
    require(near(math::max(math::mag(velocity)),2),"velocity magnitude");
    require(near(math::max(math::mag(ops.curl(velocity))),0),"constant curl");
    require(near(math::normL2(ops.laplacian(velocity)),0),"constant vector laplacian");
    require(near(math::normL2(math::div(velocity)),0),"default vector divergence");
    const auto phi=ops.flux(velocity);
    require(near(math::fluxSum(phi,"plus_x"),12),"integrated flux was weighted twice");
    require(near(math::surfaceIntegral(snapshot,"plus_x"),18),"surface measure");
    require(near(math::surfaceAverage(snapshot,"plus_x"),3),"patch average");
    require(near(math::normL2(math::div(phi)),0),"flux conservation");
    require(near(math::normL2(ops.grad(snapshot)),0),"default gradient");
    require(near(math::average(ops.interpolate(snapshot)),3),"default interpolation");
}

void checkTensor() {
    const auto mesh=makeHexBox({4,2,1},{0,0,0},{2,3,1});
    auto runtime=RunTime::forMesh(mesh,RuntimeControl{});
    ScalarField T(mesh,FieldLocation::Cell,"T");
    for(Index i=0;i<mesh.cellCount();++i) detail::fieldData(T)[i]=mesh.cellCentre(i).x;
    T.boundary("minus_x")=fixedValue(0.);
    T.boundary("plus_x")=fixedValue(2.);
    auto control=testEquationControl("temperature");
    control.terms.emplace("diffusion",control.spatial);
    auto eq=equ::createEquation(T,control);
    Tensor3 k{};
    k[0][0]=k[1][1]=k[2][2]=2;
    eq.diffusion(2.);
    const auto isotropic=equ::faceFlux(eq,T);
    eq.reset();
    eq.diffusion(k);
    require(near(math::normL2(equ::faceFlux(eq,T)-isotropic),0),"tensor isotropic limit");
    k[0][1]=k[1][0]=.5;
    for (int mode=0;mode<3;++mode) {
        eq.reset();
        if (!mode) eq.diffusion(k);
        else {
            TensorField K(mesh,mode==1?FieldLocation::Cell:FieldLocation::Face,"K",k);
            eq.diffusion(K);
            K.fill({});
        }
        const auto flux=equ::faceFlux(eq,T);
        require(near(math::fluxSum(flux,"plus_x"),-6),"normal tensor flux");
        require(near(math::fluxSum(flux,"plus_y"),-1),"transverse tensor flux");
        require(near(math::normL2(math::div(flux)),0),"nonconservative tensor flux");
        require(near(diagnostics::relativeResidual(eq,T),0),"tensor matrix and flux disagree");
    }
    k[0][1]=4;
    try {eq.diffusion(k);} catch(const std::invalid_argument&) {return;}
    throw std::runtime_error("nonsymmetric tensor accepted");
}
void checkCase(const std::filesystem::path& path) {
    writeCaseTemplate(physics::heat::description(),path);
    std::ofstream(path/"physics/input.bs")<<"gravity (0 -9.81 0)\nK (1 0 0 0 2 0 0 0 3)\nvalues (1 2 3 4)\nsourceTable data.csv\n";
    std::ofstream(path/"physics/data.csv")<<"time,value\n0,1\n2,3\n";
    std::ofstream(path/"case.bs")<<"solver heat\nphysics physics/input.bs\n";
    ModuleDescription spec;
    spec.name="user";
    spec.physicsVector("gravity", "m/s^2", "Gravity vector.");
    spec.physicsTensor("K", "W/(m*K)", "Conductivity tensor.");
    spec.physicsArray("values", "1", "Scalar values.");
    spec.physicsTable("sourceTable", "1", "Time-dependent source table.");
    spec.solutionInteger("iterations", "Maximum correction count.").defaultValue(42).min(1);
    Case problem(path,"sample");
    const auto config=problem.read.config(spec);
    const auto& source=config.physics.table("sourceTable");
    require(config.physics.vector("gravity").y==-9.81 && config.physics.tensor("K")[1][1]==2 &&
        config.physics.array("values").size()==4 && config.solution.integer("iterations")==42,
        "typed parameters");
    require(source(-1)==1 && source(1)==2 && source(3)==3,"table interpolation and clamping");
    auto& T=problem.load.cellScalar("T");
    auto& phi=problem.create.faceScalar("phi",5);
    problem.output.select(phi);
    auto equation=problem.equation("temperature",T);
    auto clock=problem.timeStepper();
    auto& old=clock.history(T);
    problem.finalizeInitialization();
    {
        auto step=clock.beginStep();
        T.fill(9);
        step.reject();
    }
    require(clock.step()==0 && old.levels()==0 && near(math::min(T),0),"rollback changed field or history");
    clock.advance();
    equation.ddt(1,old);
    equation.source(1);
    require(equation.solve().converged(),"member solve");
    problem.output.writeIfDue(clock);
    const auto results=io::openResults(problem);
    require(results.times()==std::vector<double>{.01},"wrong saved times");
    auto frame=results.latest();
    require(frame.contains("T") && near(math::average(frame.faceScalarField("phi")),5),"face field roundtrip");
    T.fill(-1);
    frame.restore(T);
    require(near(math::min(T),.01) && near(math::min(results.at(.01).scalarField("T")),.01),"restore failed");
}
} // namespace

int main() {
    checkTimeAndMath();
    checkTensor();
    const auto path=std::filesystem::temp_directory_path()/
        ("babelsim-dsl-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    checkCase(path);
    std::filesystem::remove_all(path);
    std::cout<<"dsl_test: conservative BDF2, tensor diffusion, typed parameters, rollback and result I/O passed\n";
}
