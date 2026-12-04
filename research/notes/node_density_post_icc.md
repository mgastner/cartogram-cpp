# Node density: a compromise between input and output map

**Decision (author, 4 Dec 2026):** keep the nodes uniform on the input map
for the ICC 2027 submission, and leave the paper unchanged. Revisit after
the submission.

## The idea

The conformality nodes are uniform on the input map: 4 per lattice cell for
the optimization and 16 per cell for the evaluation (`make_r2_nodes` in
`src/inset_state/conformality_adapter.cpp`). The quadrature weights are
ω_j = w_j ρ̂(x_j)^α.

The node density does not change the objective, only the quadrature error.
With node density p on the input map, the weights ω_j = w_j ρ̂(x_j)^α / p(x_j)
approximate the same E_α. The choice p ∝ ρ̂^(1/2) places the nodes as a
compromise between the two maps:

- On the input map, the node density varies by the factor ρ̂^(1/2). On the
  output map, it varies by ρ̂^(−1/2). Neither map is favored, which mirrors
  the reasoning for α = ½.
- For α = ½, the weights become ω_j = w_j, so only β remains.

With uniform input nodes, the output map carries the whole factor ρ̂^(−1).
The velocity field of A lives on the output map. Dense regions, which are
large on the cartogram, get few nodes per unit of output area. Sparse
regions, which shrink, get crowded nodes.

## Why it was deferred

- **The quadrature error is already small.** On the ten runs of the paper,
  E½ of T on the optimization nodes and on the evaluation nodes differs by
  4.7 × 10⁻⁴ to 3.5 × 10⁻³ (relative). The optimization nodes give the lower
  value in 9 of 10 runs. The reported effects are −27 % to −56 %.
- **The evaluation nodes cover the weak spot.** They halve the node spacing
  everywhere, including where the output map is sampled sparsely. Had the
  optimizer lowered the distortion at its nodes while raising it between
  them, the evaluation nodes would show it.
- **Switching costs code and runs.** The node count per cell would vary,
  the weights would change, and every table and figure would need new runs.

## What to do

1. Measure the range of ρ̂ on the paper's maps and on maps with tiny, dense
   regions (for example, small countries on a world map). These are the
   maps on which the output map is sampled most sparsely.
2. Place nodes with density ∝ ρ̂^(1/2). The smoothed density is known before
   T0 is computed, so the nodes can still be placed before the first run of
   the flow-based algorithm and carried through it. One option is stratified
   sampling, with a node count per cell proportional to the cell's mean of
   ρ̂^(1/2) and weights divided by the local node density. The offsets
   within a cell must still avoid the triangle edges of T0, where DT0 jumps
   (see `node_offsets_post_icc.md`).
3. Compare with uniform nodes at equal node counts. Use the evaluation nodes
   as the reference, and record the quadrature error, the result of the
   optimization, and the run time.
