"""Analysis layer: contradiction analysis (ADR-11), analytic reachability, Pareto ranking, solver diagnostics."""
from .contradiction import (ContradictionConfig, VERDICTS, feasibility_test, deletion_filter, minimal_relaxation,
                            residual_attribution, verdict_from_search)
from .reachability import check as reachability_check
from .ranking import rank, pareto_fronts, physical_plausibility, CRITERIA
from .diagnostics import smc_diagnostics, replica_agreement, parameter_coverage
