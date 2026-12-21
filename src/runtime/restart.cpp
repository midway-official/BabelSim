#include "case_state.h"
#include "io/module_description_support.h"

namespace babelsim::time {
struct HistoryAccess {
    static void restore(Clock& clock,const io::Restart& state) {
        auto& group=clock.histories();
        const auto& dir=state.frame->directory();
        if (group.empty()) throw std::invalid_argument("checkpoint requires registered histories");
        for (bool previous:{true,false}) {
            io::Frame level(clock.mesh(),dir/(previous?"previous":"older"));
            if (level.data().fields.size()!=group.entries_.size())
                throw std::invalid_argument("checkpoint history field count mismatch");
            const double expected=clock.value()-state.dt-(previous?0:state.previous_dt);
            if (io::timeName(expected)!=level.data().time_name)
                throw std::invalid_argument("checkpoint history time mismatch");
            std::optional<ScalarField> flux;
            if (level.contains("phi")) flux.emplace(level.faceScalarField("phi"));
            for (auto& entry:group.entries_) {
                std::visit([&](auto* field){
                    level.restore(*field);
                    field->setBoundaryTime(expected);
                    if (flux && field->needsBoundaryFlux()) field->setBoundaryFlux(*flux);
                },previous?entry.previous:entry.older);
                entry.restoreMetadata(entry,state.step,state.dt,state.previous_dt);
            }
        }
        group.expected_=group.entries_.front().metadata();
        group.clock_=&clock;
        group.lastStep_=state.step;
        group.sealed_=true;
        group.validate();
    }
    static void capture(Clock& clock,io::Restart& state,io::OutputFields& previous,io::OutputFields& older) {
        auto& group=clock.histories();
        group.validate();
        if (group.empty() || group.lastStep_!=clock.step() || clock.pending() ||
            group.expected_->levels!=clock.step() || group.expected_->dt!=clock.dt())
            throw std::logic_error("checkpoint requires synchronized accepted histories");
        state.step=clock.step();
        state.dt=clock.dt();
        state.default_dt=clock.options_.delta_t;
        state.origin=clock.origin_;
        state.variable=clock.variable_steps_ || clock.value_!=static_cast<double>(
            static_cast<long double>(clock.origin_)+static_cast<long double>(clock.step_)*clock.options_.delta_t);
        state.previous_dt=group.expected_->previousDt;
        for (const auto& entry:group.entries_) {
            std::visit([&](auto* field){previous.add(*field);},entry.previous);
            std::visit([&](auto* field){older.add(*field);},entry.older);
        }
    }
};
}
namespace babelsim {
void Case::Implementation::restoreState() {
    if ((output.checkpoint_interval || restart.step) && (!clock || clock->histories().empty()))
        throw std::invalid_argument("checkpoint requires problem.timeStepper() and at least one history");
    if (!restart.frame) return;
    const auto& request=definition.restart;
    for (const auto& name:request.fields)
        if (!find(name)) throw std::invalid_argument("unknown restart field: "+name);
    if (request.checkpoint && restart.frame->data().fields.size()!=fields.size())
        throw std::invalid_argument("checkpoint field count differs from current solver");
    for (auto& record:fields) {
        const bool selected=request.checkpoint ||
            (request.fields.empty()?record.source==FieldSource::File:listed(request.fields,record.name));
        if (selected) std::visit([&](auto& field){ restart.frame->restore(*field); },record.value);
    }
    if (auto* flux=find("phi");flux && (request.checkpoint || listed(request.fields,"phi"))) {
        const auto* scalar=std::get_if<std::shared_ptr<ScalarField>>(&flux->value);
        if (scalar && flux->location()==FieldLocation::Face)
            for (auto& record:fields) if (record.location()==FieldLocation::Cell)
                std::visit([&](auto& field){
                    if (field->needsBoundaryFlux()) field->setBoundaryFlux(**scalar);
                },record.value);
    }
    if (request.checkpoint) time::HistoryAccess::restore(*clock,restart);
    restart.frame.reset();
}
void Case::Implementation::checkpoint() {
    if (!output.checkpoint_interval || last_checkpoint==run_time.step() || !clock || clock->step()==0) return;
    if (clock->step()%output.checkpoint_interval && !clock->finished()) return;
    io::Restart state;
    state.method=detail::module_description::timeName(run_time.methods().time);
    io::OutputFields previous,older;
    time::HistoryAccess::capture(*clock,state,previous,older);
    io::writeCheckpoint(paths.series/"checkpoints"/io::timeName(clock->value()),mesh,parallel,definition.solver,
                        state,clock->value(),allFields(),previous,older);
    last_checkpoint=clock->step();
}
}
