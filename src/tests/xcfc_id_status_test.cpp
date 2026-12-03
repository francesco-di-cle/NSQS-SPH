// Pure safe-failure predicate test.  This constructs status records only: it
// does not build a TOV star, run SPH density, solve a constraint, relax, or
// evolve anything.
#include "xcfc_id.hpp"

#include <cstdio>

using namespace xcfc;

namespace {

int failures=0;

void check(bool condition,const char* label) {
    if (condition) return;
    std::fprintf(stderr,"FAIL: %s\n",label);
    ++failures;
}

IDStats accepted_id_status() {
    IDStats s;
    s.metric_solves=2;
    s.metric_solvers_converged=true;
    s.gradh_density_required=true;
    s.gradh_density_evaluated=true;
    s.gradh_density_converged=true;
    s.fixed_point_converged=true;
    s.n_recover_fail=0;
    s.primitive_recovery_converged=true;
    s.finite=true;
    s.completed_cleanly=true;
    return s;
}

RelaxStats accepted_relax_status() {
    RelaxStats s;
    s.steps=4;
    s.metric_solves=3;
    s.metric_solvers_converged=true;
    s.gradh_density_required=true;
    s.gradh_density_evaluated=true;
    s.gradh_density_converged=true;
    s.n_recover_fail=0;
    s.primitive_recovery_converged=true;
    s.n_sound_speed_fail=0;
    s.sound_speeds_admissible=true;
    s.requested_steps_completed=true;
    s.final_reclosure_completed=true;
    s.finite=true;
    s.completed_cleanly=true;
    return s;
}

} // namespace

int main() {
    IDStats id=accepted_id_status();
    check(static_id_status_accepted(id),"fully accepted ID status");
    { IDStats q=id; q.metric_solvers_converged=false;
      check(!static_id_status_accepted(q),"ID metric failure rejects"); }
    { IDStats q=id; q.gradh_density_evaluated=false;
      check(!static_id_status_accepted(q),"missing required GradH status rejects"); }
    { IDStats q=id; q.gradh_density_converged=false;
      check(!static_id_status_accepted(q),"GradH exhaustion rejects"); }
    { IDStats q=id; q.fixed_point_converged=false;
      check(!static_id_status_accepted(q),"ID fixed-point exhaustion rejects"); }
    { IDStats q=id; q.n_recover_fail=1;
      check(!static_id_status_accepted(q),"ID recovery failure rejects"); }
    { IDStats q=id; q.finite=false;
      check(!static_id_status_accepted(q),"nonfinite ID rejects"); }
    { IDStats q=id; q.completed_cleanly=false;
      check(!static_id_status_accepted(q),"unclean ID completion rejects"); }
    { IDStats q=id; q.gradh_density_required=false;
      q.gradh_density_evaluated=false; q.gradh_density_converged=false;
      check(static_id_status_accepted(q),"non-GradH path is not falsely gated"); }

    RelaxStats relax=accepted_relax_status();
    check(relax_status_accepted(relax),"fully accepted relaxation status");
    { RelaxStats q=relax; q.metric_solvers_converged=false;
      check(!relax_status_accepted(q),"relax metric failure rejects"); }
    { RelaxStats q=relax; q.gradh_density_converged=false;
      check(!relax_status_accepted(q),"relax GradH exhaustion rejects"); }
    { RelaxStats q=relax; q.primitive_recovery_converged=false;
      check(!relax_status_accepted(q),"relax recovery failure rejects"); }
    { RelaxStats q=relax; q.sound_speeds_admissible=false;
      check(!relax_status_accepted(q),"relax sound-speed failure rejects"); }
    { RelaxStats q=relax; q.requested_steps_completed=false;
      check(!relax_status_accepted(q),"partial relaxation rejects"); }
    { RelaxStats q=relax; q.final_reclosure_completed=false;
      check(!relax_status_accepted(q),"missing final reclosure rejects"); }
    { RelaxStats q=relax; q.finite=false;
      check(!relax_status_accepted(q),"nonfinite relaxation rejects"); }
    { RelaxStats q=relax; q.completed_cleanly=false;
      check(!relax_status_accepted(q),"unclean relaxation rejects"); }

    std::printf("xcfc_id_status_test: %s\n",failures?"FAIL":"PASS");
    return failures?1:0;
}
