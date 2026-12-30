# Copyright (c) 2016. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Commandline interface for MHC Binding Prediction
"""

from .args import (
    mhc_binding_predictor_from_args,
    mhc_alleles_from_args,
    make_mhc_arg_parser,
    add_mhc_args,
    predictor_catalog,
    predictors_from_args,
)

__all__ = [
    "add_mhc_args",
    "make_mhc_arg_parser",
    "mhc_alleles_from_args",
    "mhc_binding_predictor_from_args",
    "mhc_predictors",
    "predictor_catalog",
    "predictors_from_args",
]


def __getattr__(name):
    if name == "mhc_predictors":
        from .args import mhc_predictors
        globals()[name] = mhc_predictors
        return mhc_predictors
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


def __dir__():
    return sorted(set(globals()) | set(__all__))
