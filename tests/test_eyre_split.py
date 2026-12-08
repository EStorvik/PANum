import numpy as np

from panum import DoubleWellPolynomial


def test_eyre_split() -> None:

    doublewell = DoubleWellPolynomial()
    xx = np.linspace(0, 1, 100)

    assert np.allclose(doublewell(xx), doublewell.c(xx) - doublewell.e(xx))
    assert np.allclose(
        doublewell.prime(xx), doublewell.cprime(xx) - doublewell.eprime(xx)
    )
