"""Independent Python reference implementation of the handbook formulas.

Written from the formulas in the book (not from the book's `market_risk`
package, whose source is not part of the PDF). It deliberately leans on
numpy/scipy primitives (scipy.stats distributions, numpy.linalg.eigh,
scipy.optimize) so that agreement with the hand-written C++ is meaningful.
"""
from .reference import *  # noqa: F401,F403
