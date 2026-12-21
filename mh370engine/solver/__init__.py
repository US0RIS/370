"""Solver layer (ADR-2/3/4): arc-bridging SMC, parallel tempering, feasibility search, backward / MITM, dedup."""
from .program import ProgramSpace, Program, sample_prior, log_prior, to_params
from .problem import Problem, Stage, zscore
from .smc import ArcBridgingSMC, SMCConfig, family_codes
from .pt import ParallelTempering, PTConfig, split_rhat
from .mcmc import Kernel, Target
from .dedup import dedup, history_distance
from . import feasibility, backward
