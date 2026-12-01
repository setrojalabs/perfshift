"""Double-robust performance attribution with explicit sampling designs.

Scores must be fixed independently of the evaluation samples. Attribution is
descriptive; it does not identify an intervention effect.
"""
from .api import (SurveyPair, Decomposition, decompose, infer, metric,
                  project_measure, shapley, continuous_moments)
from .reporting import contrast, diagnostics, sklearn_learner

__version__ = "0.2.0"
__all__ = ["SurveyPair", "Decomposition", "decompose", "infer", "metric",
           "project_measure", "shapley", "continuous_moments", "contrast",
           "diagnostics", "sklearn_learner"]
