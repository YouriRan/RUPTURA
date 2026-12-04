"""The brain of the self-driving laboratory: batch Bayesian optimization of two objectives under a constraint.

The brain is that of the core (BayesianOptimization in src/optimization.h), which the Optimization of an input uses as
well. Each objective and the constraint have a Gaussian-process surrogate on the unit cube. A batch is filled one setup
at a time. ParEGO (Knowles, IEEE Trans. Evol. Comput. 10 (2006) 50) draws a random weighting of the two objectives and
scalarizes them; the next setup maximizes the expected improvement of that scalarization (Jones et al., J. Global Optim.
13 (1998) 455) times the probability that the constraint holds (Gardner et al., ICML 2014), or, before any setup meets
the constraint, that probability alone. The surrogates then take their own prediction at that setup as if it had been
measured (Kriging believer; Ginsbourger et al., 2010), so that the next setup of the batch goes elsewhere. Without a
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


def propose_batch(inputs, objectives, constraint, target, batch_size, rng):
    """The next batch of setups on the unit cube.

    inputs: (n, d) setups of the finished runs on the unit cube; objectives: (n, 2), both maximized; constraint: (n,),
    which must reach target, or None for a search without a constraint; rng: a numpy generator, which seeds the batch.
    """
    constrained = constraint is not None
    return np.array(ruptura.propose_batch(
        np.asarray(inputs, dtype=float).tolist(), np.asarray(objectives, dtype=float).tolist(),
        np.asarray(constraint, dtype=float).tolist() if constrained else [], float(target) if constrained else 0.0,
        batch_size, int(rng.integers(2**62))))
