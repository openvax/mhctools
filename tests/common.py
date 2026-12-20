# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

from functools import wraps
import subprocess

import pytest

from mhctools.optional_backend import probe_executable


def write_mhcflurry_models(root, *, presentation=True):
    """Write a minimal on-disk model inventory and return the affinity weights."""
    affinity = root / "affinity_predictor" if presentation else root
    affinity.mkdir(parents=True, exist_ok=True)
    (affinity / "manifest.csv").write_text("model_name,allele,config_json\ntest,pan-class1,{}\n")
    (affinity / "allele_sequences.csv").write_text("allele,sequence\nHLA-A*02:01,ABC\n")
    weights = affinity / "weights_test.npz"
    weights.write_bytes(b"first")
    if presentation:
        (root / "weights.csv").write_text(
            ",intercept,affinity_score,processing_score\nwithout_flanks,-7,11,3\n")
        processing = root / "processing_predictor_without_flanks"
        processing.mkdir()
        (processing / "manifest.csv").write_text("model_name,config_json\ntest,{}\n")
        (processing / "weights_test.npz").write_bytes(b"processing")
    return weights


def process_is_running(pid):
    """Whether an owned POSIX test child is executing, rather than a zombie."""
    result = subprocess.run(
        ["ps", "-p", str(pid), "-o", "stat="], capture_output=True, text=True)
    assert not result.stderr, result.stderr
    assert result.returncode in (0, 1), result
    state = result.stdout.strip()
    return bool(state) and not state.startswith("Z")


def require_executable(program, args=("--help",)):
    """Skip absent optional tools; fail when an installed tool cannot launch."""
    capability = probe_executable(program, args=args)
    if not capability.located:
        pytest.skip(capability.reason)
    if not capability.runnable:
        pytest.fail(capability.reason, pytrace=False)


def ok_(b, msg=None):
    if not msg:
        assert b
    else:
        assert b, msg

def eq_(x, y, msg=None):
    if msg is None:
        assert x == y
    else:
        assert x == y, msg

def neq_(x, y, msg=None):
    if msg is None:
        assert x != y
    else:
        assert x != y, msg

def gt_(x, y, msg=None):
    if msg is None:
        assert x > y
    else:
        assert x > y, msg

def gte_(x, y, msg=None):
    if msg is None:
        assert x >= y
    else:
        assert x >= y, msg


def lt_(x, y, msg=None):
    if msg is None:
        assert x < y
    else:
        assert x < y, msg

def lte_(x, y, msg=None):
    if msg is None:
        assert x <= y
    else:
        assert x <= y, msg

class assert_raises:
    def __init__(self, *exception_types):
        self.exception_types = exception_types

    def __enter__(self):
        pass
    
    def to_string(self):
        return " or ".join(["%s" % e for e in self.exception_types])
    
    def __exit__(self, type, value, traceback):
        if type is None:
            raise AssertionError("Expected exception %s not raised" % self.to_string())
        if type not in self.exception_types:
            raise AssertionError("Expected exception %s, got %s" % (self.to_string(), type))
        return True
    
def raises(*exception_types):    
    def decorator(f):
        @wraps(f)
        def wrapper(*args, **kwargs):
            with assert_raises(*exception_types):
                f(*args, **kwargs)
        return wrapper
    return decorator
