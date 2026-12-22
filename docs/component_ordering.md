# Component ordering follow-up

The [execution order](../README.md#component-execution-order) is fixed for the
simulation. The internal execution plan records the initial SCCs, actual
backward component pairs and number of connected inputs on those pairs.

## Engineering network regression tests

Plan one fast, headless pytest module, `tests/test_network_topologies.py`, for
the next ESCLab maintenance session. 
Use small test components with explicit starting values and the default
`Model.step()` path. 

| Network | Independent check |
| --- | --- |
| Feedforward branches and merge | Calculate the expected output of each branch and the merged result directly. |
| Single recycle loop | Compare with the closed-form solution of `x = b + g*x` for `0 < g < 1`. |
| Splitter, parallel branches, mixer and recycle | Check branch flows, total mass balance and mixed outlet enthalpy. |
| Two interacting recycle loops | Solve the small linear balance equations independently with `numpy.linalg.solve`. |
| Two cyclic subsystems in series | Solve upstream first, use its result to solve downstream and verify upstream execution precedence. |
| Nonlinear thermal recycle | Change the inlet temperature between steps. Check both equilibria against an independent scalar energy balance. |

For each case, rebuild the model with shuffled connection insertion while
holding component registration fixed. Compare execution order, ordinary pass
counts and outputs. Require finite results, agreement with the reference
within stated tolerances and convergence within a generous pass budget.
Avoid fixing a particular tear or exact pass count across solver versions.

Add one deliberately divergent recycle with a short iteration limit to
verify that the checks detect failure. Count ordinary passes as
`model.iteration + 1`. Inspect each connection's `last_step_is_converged`
and check the final equation residual independently. The final calculation
pass sets `model.is_converged` even after the iteration limit.

Keep algorithm comparisons, timing studies and solver changes outside this
module. If a plant failure exposes a missing case, reproduce it with the
smallest practical network.

## Initial guess guidance

This diagnostic is independent of the regression tests above.

- [ ] Provide a modeler-facing diagnostic after connections are complete and
  before the first calculation. List source output and destination input names
  for feedback paths, including self-loops. Group shared sources so one
  initialized output can cover multiple destinations.
- [ ] Distinguish forward inputs expected to inherit a fresh value, feedback
  with an initialized source, and feedback relying on the destination guess.
  Highlight missing values and distinguish implicit input defaults from
  intentional guesses. Check array values as well as scalars.
- [ ] Treat unconnected inputs, physical state initialization and dependencies
  used during simultaneous equation assembly separately. A structural tear
  identifies a possible first-read dependency. Confirm actual value availability
  before calling a user-supplied guess mandatory. A black-box component may
  skip an input or leave an output unset.
- [ ] Consider how diagnostic information could be effectively displayed in the
  network plotter tool. Special formatting or symbols for tearing variable connections,
  subcycles, etc. may be valuable. Connections that require initial guesses versus
  those that are computed from upstream components on the first pass.

Preserve existing initialization behavior until this diagnostic has been
evaluated.
