# Component ordering follow-up

The [execution order](../README.md#component-execution-order) is fixed for the
simulation. The internal execution plan records the initial SCCs, actual
backward component pairs and number of connected inputs on those pairs.

## Initial guess guidance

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

Preserve existing initialization behavior until this diagnostic has been
evaluated. A future topology suite should also check reproducibility,
convergence and physical outputs across representative network structures.
