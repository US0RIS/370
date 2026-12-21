"""Observation models (api.ObservationModel implementations), keyed by Observation.model.

get_models() returns {name: model}. Models: bto, bfo, bfo_logon (satcom_models), radar_position, logon, fuel_mefe,
limits (kinematic_models), viirs_light (viirs), coverage, debris_drift (coverage; debris is a NotImplemented
placeholder). See docs/engine/MODELS.md and CONSTRAINTS.md.
"""
from .satcom_models import BtoModel, BfoModel, BfoLogonModel
from .kinematic_models import RadarModel, LogonModel, FuelModelObs, LimitsModel
from .viirs import ViirsModel
from .coverage import CoverageModel, DebrisModel

MODEL_CLASSES = (BtoModel, BfoModel, BfoLogonModel, RadarModel, LogonModel, FuelModelObs, LimitsModel, ViirsModel,
                 CoverageModel, DebrisModel)


def get_models(**kwargs) -> dict:
    """Instantiate every model. kwargs: {model_name: {constructor kwargs}} (e.g. coverage={'offset_sigma_km': 3})."""
    return {c.name: c(**kwargs.get(c.name, {})) for c in MODEL_CLASSES}
