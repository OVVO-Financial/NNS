"""Check the label example with ovvo-nns using python book/scripts/ch23_labels.py."""

import numpy as np
from nns import nns_boost, nns_stack


def predict(x_train, labels, x_test):
    settings = dict(type="CLASS", random_seed=123, status=False)
    boost = nns_boost(x_train, labels, x_test, learner_trials=100, **settings)
    stack = nns_stack(x_train, labels, x_test, **settings)
    return {"boost": boost["results"], "stack": stack["stack"]}


def test_binary_labels():
    rng = np.random.default_rng(123)
    x_train = rng.normal(size=(200, 4))
    labels = (x_train[:, 0] + x_train[:, 1] ** 2 > 1).astype(int) + 1
    x_test = rng.normal(size=(50, 4))
    original = predict(x_train, labels, x_test)
    recoded = predict(x_train, labels - 1, x_test)
    for name in original:
        result = np.asarray(original[name])
        np.testing.assert_equal(result.shape, (len(x_test),))
        np.testing.assert_array_equal(np.unique(result), [1, 2])
        np.testing.assert_array_equal(result, np.asarray(recoded[name]) + 1)
        print(f"{name}: all {result.size} decoded predictions agree")


if __name__ == "__main__":
    test_binary_labels()
