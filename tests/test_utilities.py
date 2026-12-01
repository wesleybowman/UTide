import copy
import pickle
import sys

from utide._ut_constants import _ut_constants_fname
from utide.utilities import Bunch, loadbunch


def test_load_constants_without_unpickling_attribute_error():
    errors = []

    def trace(_frame, event, arg):
        if event == "exception":
            error = arg[1]
            if isinstance(error, AttributeError) and "__setstate__" in str(error):
                errors.append(str(error))
        return trace

    previous_trace = sys.gettrace()
    sys.settrace(trace)
    try:
        constants = loadbunch(_ut_constants_fname, masked=False)
    finally:
        sys.settrace(previous_trace)

    assert not errors
    assert constants.const.name[0].strip() == "Z0"


def test_bunch_pickle_and_copy_roundtrip():
    nested = Bunch(a=1, sub=Bunch(x=2.5))
    for proto in range(pickle.HIGHEST_PROTOCOL + 1):
        restored = pickle.loads(pickle.dumps(nested, protocol=proto))
        assert isinstance(restored, Bunch)
        assert isinstance(restored.sub, Bunch)
        assert restored == nested

    cloned = copy.deepcopy(nested)
    assert isinstance(cloned, Bunch)
    assert isinstance(cloned.sub, Bunch)
    assert cloned == nested

    empty = Bunch(k="v")
    empty.__setstate__(None)
    assert empty.k == "v"
