# Graphs of circuits

`electra-graph` answers three questions beside the simulation: in which order things depend on each other, how long they take, and what causes what. The solvers do not need these graphs. A circuit acts in both directions, and its equations are solved together.

## Order and blocks

`Digraph::order` gives an order in which each node follows those that lead to it, or the nodes of a loop. `Digraph::blocks` gives the smallest sets that have to be solved together, each after those it depends on (algorithm of Tarjan, without recursion).

## Delay graphs

A `DelayGraph` holds events and the shortest and longest delay between them. An event happens when the last of the events before it has arrived. Each transition needs a point of its own, because rising and falling edges have different delays.

`Arrivals::window` gives the earliest and latest time of an event and `Arrivals::critical` the chain of delays behind the latest one. `Arrivals::gap` gives the time between two events, for a dead time, an overlap or the skew of two channels. Taking the latest time of one event and the earliest of the other is too strict if both follow the same buffer: this buffer cannot be slow and fast at once. The gap is therefore computed with one value for each delay.

For a path to the later event, the worst case has the delays on it at their largest values and all others at their smallest. A longer delay on the path moves the earlier event by no more than the later one. The solver takes the paths from the longest on and stops when the rest cannot give more, or when it reaches a bound that it computes first. This bound replaces the later of the two events by those before it, pair by pair, so that paths that meet share everything before. If the work limit is reached, the result is the bound, which is safe but can be wider than needed, and `exact` is false. This happens in meshes, where each event waits for many others. Above 400,000 pairs of events the bound is the latest time of one event less the earliest of the other.

`electra-circuit` gives such bounds from a circuit with tolerances: a `Study` with a measured time, `transient_corners` and `Samples::bounds`, which is `None` if a corner failed. Measure each stage in the circuit that drives it, because its delay depends on the slope of its input. `tests/circuit_delays.rs` does this for a clock buffer with two branches, and the graph then holds the skew of 300 random samples of the whole circuit in a range less than half as wide as that of separate windows.

Limits: the delays are bounds from data sheets, measurements or simulation, which the caller gives. An event cannot happen on the first of several inputs. Delays have no distribution. Crosstalk, ringing and supply droop are in the circuit and not in this graph; simulate them and put the range of the result into the delays.

Evidence: for 400 random graphs the windows and the gaps of all pairs equal the extremes over all corners of the delays (up to 1024 for each graph).

## Causal graphs

| Graph | Here | Meaning |
| --- | --- | --- |
| Directed acyclic graph (DAG) | `CausalGraph` | what acts on what (`acts_on`), also hidden variables (`Role::Hidden`) and choices of the data (`Role::Selected`) |
| Maximal ancestral graph (MAG) | `CausalGraph::project` | the same for the seen variables alone: `a -> b` for a cause, `a <-> b` for a hidden common cause |
| Partial ancestral graph (PAG) | `discover` | what all such graphs with the same independences share, with a circle where they differ |

`CausalGraph` may have loops, as circuits with feedback do. Each variable of a loop then gets the causes of the whole loop and a hidden cause in common (σ-separation). The separations stay right, but an arrow of the ancestral graph then no longer rules out a cause, neither within the loop nor from it to what it acts on. `acts_on` gives the causes themselves.

`discover` takes its independences from an `Independence`. `Observations` tests samples of measurements or of a Monte Carlo study by partial correlation. A `CausalGraph` is an `Independence` too, which shows what perfect data could tell.

Use it for data whose causes are not known, such as delays of many channels that drift together. In a simulation the connections are known: change one part and solve again, or use the sensitivities and studies of `electra-circuit`.

Limits: partial correlation sees linear dependence between normal variables. Quantities that fix each other exactly, such as two voltages of a divider, break the method, and one of them has to be left out. The number of tests can grow exponentially with the number of variables. Use `most` to limit the conditions. Samples that cannot tell, because the condition fixes a variable or has too many variables, count as independent.

Evidence:

- For 1500 random graphs, half of them with loops, the ancestral graph has the same separations as the graph of causes, for all pairs and conditions.
- For 1200 random graphs of four and five seen variables with at most six edges, each mark is compared with all graphs with the same edges and separations: tails and arrows are in all of them, and circles differ. Five more graphs each need a rule that few random graphs use. Without this rule the test fails. For rule 8 a search of several thousand graphs found none that needs it beside the other rules; it is kept as published.
- 4000 samples of a chain with a hidden cause give back its edges and arrows.

## References

- J. Zhang, "On the completeness of orientation rules for causal discovery in the presence of latent confounders and selection bias", *Artificial Intelligence* 172 (2008).
- P. Spirtes, C. Glymour, R. Scheines, *Causation, Prediction, and Search*, 2nd ed. (MIT Press, 2000).
- T. Richardson, P. Spirtes, "Ancestral graph Markov models", *Annals of Statistics* 30 (2002).
- P. Forré, J. M. Mooij, "Markov properties for graphical models with cycles and latent variables", arXiv:1710.08775 (2017).
- R. Tarjan, "Depth-first search and linear graph algorithms", *SIAM Journal on Computing* 1 (1972).
