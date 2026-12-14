"""The brain of the self-driving laboratory: batch Bayesian optimization of two objectives under constraints.

The brain is that of the core (BayesianOptimization in src/optimization.h), which the Optimization of an input uses as
well. Each objective and each constraint have a Gaussian-process surrogate on the unit cube. A batch is filled one setup
at a time. The next setup maximizes the expected improvement of the hypervolume that the setups which meet the
constraints dominate (Emmerich et al., IEEE Trans. Evol. Comput. 10 (2006) 421), exact for two objectives, times the
probability that every constraint holds (Gardner et al., ICML 2014), or, before any setup meets the constraints, that
probability alone; a setup within 0.02 of a bound of the cube moves onto it where that does not lower the acquisition.
The surrogates then take their own prediction at that setup as if it had been measured (Kriging believer; Ginsbourger
et al., 2010), so that the next setup of the batch goes elsewhere; setups that still run are taken so first. Without a
constraint, every setup counts as feasible.
"""

import numpy as np

import ruptura


def pareto_front(objectives):
    """Mask of the points that no other point beats in both objectives (both maximized)."""
    return np.array(ruptura.pareto_front(np.asarray(objectives, dtype=float).reshape(-1, 2).tolist()), dtype=bool)


def hypervolume(objectives, reference):
    """Area that the points of a two-objective maximization dominate above the reference point."""
    return ruptura.hypervolume(np.asarray(objectives, dtype=float).reshape(-1, 2).tolist(), list(map(float, reference)))


def propose_batch(inputs, objectives, constraint, target, batch_size, rng, pending=None):
    """The next batch of setups on the unit cube.

    inputs: (n, d) setups of the finished runs on the unit cube; objectives: (n, 2), both maximized; constraint: (n,) or
    (n, m), which must reach target, a number or m of them, or None for a search without a constraint; rng: a numpy
    generator, which seeds the batch; pending: (p, d) setups that still run, which the batch avoids.
    """
    inputs = np.asarray(inputs, dtype=float)
    constrained = constraint is not None
    return np.array(ruptura.propose_batch(
        inputs.tolist(), np.asarray(objectives, dtype=float).tolist(),
        np.asarray(constraint, dtype=float).reshape(len(inputs), -1).tolist() if constrained else [],
        np.atleast_1d(np.asarray(target, dtype=float)).tolist() if constrained else [], batch_size,
        int(rng.integers(2**62)), [] if pending is None else np.asarray(pending, dtype=float).tolist()))
