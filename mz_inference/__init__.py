"""
MS Inference Module.

This module contains inference core logic:
- MzInference: m/z metabolite inference based on reference networks
"""

from .mz_inference import InferanceDataProcessor

__version__ = "1.0.0"
__all__ = ["InferanceDataProcessor"]
