# GraphSplit manual

## 0. Before you do anything else

GraphSplit does not read `dt.cc` directly. First run
[DDSync](https://github.com/eliasrh/DDSync) on the differential-time data and
retain its `theta/` and `thetastd/` directories. See Elías Rafn Heimisson and
Yifan Yu, “DDSync: Graph-Based Denoising of Differential Travel-Time
Observations with Applications to Pick Reconstruction and Path-Difference
Tomography,” *Seismological Research Letters* (2026),
[doi:10.1785/0220260086](https://doi.org/10.1785/0220260086).

GraphSplit operates on the synchronized station-phase arrival-time potentials
rather than returning to the much larger `dt.cc` representation. This is a key
part of its computational efficiency. Choosing the matching catalog is
essential because the event IDs connect locations to synchronized times.

DDSyncJulia accepts arbitrary decimal integer IDs. If they do not form the
complete range `1:N`, it assigns sequential IDs in catalog row order and
writes `catalog_seq.txt` and `event_id_map.csv` beside its synchronized
differential-time output. Its `theta` and `std_theta` files then use those
sequential IDs, including their reference-event columns. In this case,
set GraphSplit's `io.catalog_file` to **`catalog_seq.txt`**, not the original
catalog. Preserve `event_id_map.csv` with the results to translate relocated
IDs back to the external catalog. GraphSplit settings that name particular
events, such as gauge pins or fixed depths, must use the mapped IDs too.

When the input IDs already form `1:N`, DDSyncJulia preserves them and the
original catalog remains the appropriate input. MATLAB DDSync does not have
automatic mapping: reindex its catalog and pair headers consistently before
running, then use that same catalog in GraphSplit.

DDSync's normal `dt_sync.cc` always retains the original external IDs. When
mapping was needed, `dt_sync_seq.cc` contains the same synchronized values
under sequential IDs. These differential-time files are useful for other
relocation programs; GraphSplit needs only the matching catalog and theta
directories.

Reordering catalog rows is safe when each ID remains attached to its event.
Filtering can also preserve the original IDs, although removing a reference
event can remove its Stage-1 constraints. Renumbering IDs after synchronization
is different: doing so in only the catalog breaks its correspondence with
theta values and reference events. Use the existing mapping throughout a
pipeline rather than creating a new one at each stage.

Users supplying compatible theta files without DDSync must maintain the same
correspondence themselves. GraphSplit permits gaps, but its numeric file
reader requires positive integer IDs no larger than 9,007,199,254,740,991
(`2^53 - 1`). Larger IDs are rejected to prevent silent rounding. Reindex
all ID-bearing inputs together before GraphSplit if external IDs exceed
this range; DDSyncJulia's sequential outputs already satisfy the requirement.

## 1. What the two stages solve

DDSync represents a kept station–phase observation by a synchronized potential
`theta`. For event `i`, reference event `r`, and one station–phase group,
GraphSplit predicts

```text
theta_i - theta_r = (t0_i - t0_r) + (T_i - T_r).
```

Stage 1 uses these reference-centered star observations to improve the seed
catalog. Stage 2 builds a sparse local event graph and uses only graph edges
whose two theta entries share the same DDSync reference:

```text
theta_i - theta_j = (t0_i - t0_j) + (T_i - T_j).
```

Here `t0` is the correction to the catalog origin time. A positive value moves
the origin later. GraphSplit applies it to the year/month/day/hour/minute/second
fields in each relocated catalog, in the same practical style as HypoDD, and
also writes the four-component local shift separately for every event ID.

Both stages use robust Gauss–Newton/Huber IRLS. The Jacobian is never assembled
as a general sparse matrix. Its forward and adjoint products are evaluated
observation by observation, and the normal equations are solved by PCG with a
per-event 4×4 block-Jacobi preconditioner. Memory is linear in events,
observations, graph edges, and theta entries—not quadratic in the event count.

## 2. Prepare a run

Keep a project directory such as:

```text
my_run/
  graphsplit.toml
  catalog.txt
  stations.txt
  vm.txt
  theta/
  thetastd/
```

Copy `config/graphsplit_template.toml` into it. Paths in the TOML are resolved
relative to that TOML, so the runner can be launched from anywhere:

```bash
julia --project=/path/to/GraphSplit.jl \
  /path/to/GraphSplit.jl/run_graphsplit.jl \
  /path/to/my_run/graphsplit.toml
```

GraphSplit recursively merges the supplied file over internal defaults. It
warns about unknown keys rather than silently ignoring misspellings. The
complete default surface is in `config/graphsplit_complete.toml`. The
plain-language [configuration reference](CONFIGURATION_REFERENCE.md) explains
every key, including units, zero behavior, parameter interactions, and worked
examples.

## 3. Starting without single-event catalog locations

The default `initialization.mode = "catalog"` uses each input hypocenter as its
own seed. When those hypocenters are unavailable or intentionally excluded,
GraphSplit can begin every event at one common location and perform the
complete location from DDSync theta data:

```toml
[initialization]
mode = "common_centroid"
```

`common_centroid` uses the mean local x, y, and depth of the input catalog.
Alternatively, specify an approximate cluster location explicitly:

```toml
[initialization]
mode = "common_manual"
latitude = 64.0200
longitude = -21.2100
depth_km = 3.0
```

These are starting guesses, not fixed locations or additional observations.
Stage 1 uses the station geometry, travel-time model, and theta-reference
differences to separate the coincident events and determine their locations.
GraphSplit therefore requires `run.prelocation = true` for both common modes.
Stage 2 is built only after Stage 1; constructing a nearest-neighbor graph
directly from coincident points would give arbitrary pairs.

The input catalog is still required for persistent event IDs, origin times, and
auxiliary columns. With a common mode, its latitude, longitude, and depth
columns no longer provide individual seeds. If usable calendar origin times are
not available, set `catalog.origin_time_columns = []`; the catalog time-like
fields will then remain unchanged and the `dt0_s` shift sidecar is the timing
result. The native lookup-table
coverage check includes both the input catalog footprint and the overridden
common seed.

## 4. Travel-time model

### Native table lifecycle

With `travel_time.type = "lookup"`, GraphSplit:

1. reads the velocity model and computes its SHA-256 digest;
2. opens an existing `.gstt` table and reads its geometry and axes;
3. checks model digest, requested geometry, grid spacing, event/station depth,
   and source–station distance coverage;
4. reuses it if compatible, otherwise rebuilds it when `auto_rebuild = true`.

The table stores Float32 travel times for P and S. Coordinates and nonlinear
calculations remain Float64. The two cubes are memory-mapped, so the operating
system pages only the portions used. Set `lookup.maximum_table_gib` to a
resource limit; a larger table is refused unless `allow_large_table = true`.

### Geometry choice

Cartesian geometry is the local flat-Earth approximation and is appropriate
when the aperture is small enough for the intended precision. Radial geometry
uses exact spherical source–station central angle in the lookup and evaluates
the spherical chain rule in the relocation Jacobian. It is the safer default
for wider networks.

`horizontal_step_m` is a range increment in Cartesian mode and a surface-arc
increment, converted internally to radians, in radial mode.

### Defining layers in the velocity model

In lookup mode, `travel_time.velocity_model_file` supplies Vp and Vs as a
function of depth. List depths in km, positive downward, and velocities in
km/s. The depths may be irregularly spaced. Between distinct depths
GraphSplit interpolates each velocity linearly. Equal velocities at the two
ends of an interval give a constant layer.

To introduce a sharp boundary, enter its depth twice. The first row gives
the values approached from above. The second gives the values at the
boundary and starts the interval below. For example, this `vm.txt` defines
a fast bed only 20 m thick.

```text
# depth_km  Vp_km_s  Vs_km_s
0.000       4.0      2.3
2.020       4.0      2.3
2.020       6.0      3.5
2.040       6.0      3.5
2.040       4.0      2.3
```

Vp jumps to 6 km/s at 2.020 km and returns to 4 km/s at 2.040 km. Beyond
the listed depths GraphSplit extends the shallowest and deepest velocities
on their respective sides. The [file format guide](FILE_FORMATS.md#velocity-model)
also gives a fast half-space example and the four-column layout with radius.

### Choosing the lookup grid

The native builder samples the velocity profile at integer multiples of
`lookup.depth_step_m`, in metres. At the default of 50 m, the nodes on either
side of the bed above are at 2.000 and 2.050 km. Both sample Vp of 4 km/s, so
the fast bed disappears from the travel-time calculation. To put four depth
samples in this bed, edit the existing `[lookup]` section of your TOML file.

```toml
[lookup]
depth_step_m = 5.0
```

The 5 m grid samples the fast material at 2.020, 2.025, 2.030 and 2.035 km.
A finer depth step adds nodes throughout the table and increases the build
time and storage.

Where thin layers matter, choose a depth step that puts several nodes inside
them and aligns important interfaces where practical. Check that the table
extends deep enough to include any refractor or turning path that could give
the first arrival, even if all events are shallower. Rebuild with half the
depth and horizontal steps and compare times and slopes over the offsets and
depths you use. To test a change to `lookup.maximum_depth_km` alone, use a
new table file or force a rebuild with
`julia --project=. build_travel_times.jl graphsplit.toml --force`.

During relocation GraphSplit interpolates the stored **travel times**
trilinearly in range (central angle in radial mode), event depth and station
depth. The relocation gradients come from the same interpolant.
`lookup.station_depth_step_m` controls the spacing of station-depth slices
used for station elevations. It must be at least `lookup.depth_step_m`.

### First arrivals and head waves

The native builder solves the isotropic eikonal equation by first-order fast
sweeping, once for P and once for S at each station-depth slice. A head wave
can therefore be the predicted first arrival. For a source and receiver at
the surface of a slow layer over a faster one, the direct wave arrives first
at short offsets. At sufficiently long offsets, travel along the fast side
of the interface saves more time than the descent and ascent cost. Beyond
that crossover the critically refracted wave arrives first.

For the [two-layer example](FILE_FORMATS.md#velocity-model), put the source
and receiver at the surface in Cartesian geometry. With interface depth
$h=2$ km and P velocities $V_1=4$ and $V_2=6$ km/s, the analytic crossover
is $2h\sqrt{(V_2+V_1)/(V_2-V_1)}$, or **8.94 km**.
At 4 km offset, the direct P wave and GraphSplit both give 1.000 s. At
16 km, the direct wave takes 4.000 s and the head wave takes 3.412 s.
GraphSplit gives **3.416 s** with 25 m depth and range steps. The finite grid
can round the change in slope near the crossover.
[Two-layer travel-time relations (USGS, figure 2 and equation 2).](https://pubs.usgs.gov/of/1984/0746/report.pdf)

![Left, repeating the 2 km depth gives a sharp P velocity jump. Right, GraphSplit follows the direct P arrival at short offsets and the head wave beyond the 8.94 km crossover.](figures/velocity-model-first-arrivals.svg)

Both geometries use one depth profile everywhere. A fast layer in the file
extends across the entire model, horizontally in Cartesian geometry or as a
concentric shell in radial geometry. Dipping interfaces and local fast
lenses require a laterally varying model. A buried slow layer can delay
paths that cross it without producing a distinct first-arrival branch at the
surface. The lookup stores one earliest time per phase. Branch labels, later
arrivals, reflections, conversions and amplitudes are outside its scope. A
weak head wave may arrive before the phase picked on a waveform.

### Vertical convention

The default is depth positive down. Station lookup depth is `-elevation_m`, so
stations above sea level have negative station depth. `event_vertical` can
adapt unusual catalogs, but it should normally remain `positive_depth`.

### Constant-velocity mode

`travel_time.type = "constant"` bypasses table construction and uses
`vp_ms`/`vs_ms`. This is useful for tests and controlled synthetic problems,
not as a default field model.

## 5. Observation filters

- `minimum_theta_degree`: requires the DDSync degree column when it exists.
- `maximum_sigma_s`: optional upper limit on the combined theta uncertainty;
  zero disables it.
- `minimum_observations_per_pair`: requires this many station–phase
  contributions on an event graph edge.
- `minimum_observations_per_event`: iteratively removes observations attached
  to weakly supported events; zero disables it.
- `minimum_component_size`: rejects DD observations in small geometry-graph
  components; zero disables it.

When no thetaStd file exists, GraphSplit uses the configured sigma floor and
cannot apply a degree filter for that group.

## 6. Event graph

`graph.neighbors` selects exact k-nearest candidates in `xy`, `xyz`, or
depth-scaled `xyz_scaled` coordinates. `mutual = true` keeps an edge only when
each event selects the other, which limits hubs. `maximum_degree` is then
enforced globally.

`maximum_distance_km` adds a hard radius. Zero disables it. The optional
minimum-degree pass can restore under-connected events from the candidate set.
`ensure_connected` can add available candidate edges between components, but it
cannot bridge farther than `maximum_bridge_distance_km` when that limit is set.

Spectral-style augmentation is available in the complete TOML. It uses an
approximate Fiedler vector to prioritize a small number of graph-stiffening
edges. Leave it disabled until the base graph diagnostics show a need.

## 7. Solver and gauges

The default gauge constrains only mean origin-time adjustment. That leaves the
catalog's spatial frame determined by the travel-time geometry and stations,
while removing the exact relative-time null mode.

For a weakly anchored first pass, `zero_mean = "xyzt0_scaled"` adds weak mean
spatial-update constraints after converting metres to seconds with
`reference_velocity_ms`. Avoid the unscaled form unless its units are
deliberately understood.

Pinned mode makes chosen update entries inactive exactly:

```toml
[gauge]
mode = "pin"
pin_event_ids = [101, 202]
pin_fields = "xyz"
pin_reference_catalog = "trusted_catalog.txt"
```

If no trusted catalog is supplied, those events remain at their input-catalog
locations under `initialization.mode = "catalog"`, or at the overridden common
seed under a common initialization mode. A trusted catalog must contain the
same serial IDs for every pin,
but it may contain only those pinned rows. IDs—not row numbers or row order—are
matched. For example, a three-row trusted file containing IDs 3, 50, and 67 is
sufficient for `pin_event_ids = [3, 50, 67]`.

A hard pin cannot be weakened by Huber weighting, but pinning is not a
catalog-translation operator. Moving only one or a few events to a distant
absolute location and pinning them creates large residuals on their links to
the swarm. Robust weighting can then give those links very little leverage,
and the Stage-2 graph constructed after prelocation can put the displaced pins
in another component. Damping does not repair that loss of connection.

Accordingly, do not use a displaced single-event or few-event pin merely to
shift the absolute catalog. Prefer `common_centroid` or `common_manual` when
the goal is to locate without individual seed hypocenters. If a displaced-pin
sensitivity test is nevertheless attempted, use `pin_fields = "xyz"`, inspect
the pin component in `catalog_dd_graphmeta.csv`, and set both
`prelocation.huber_k` and `relocation.huber_k` to a very large value so the
connecting residuals are not treated as outliers. `gauge.constraint_weight`
has no effect on fields removed by hard pinning, and pinning `t0` is normally
unnecessary.

`linear_solver = "direct"` exists for small tests and is limited to 4000 free
parameters. Use PCG for production. Step clipping is disabled by default;
`max_event_step_m` and `max_origin_step_s` are emergency safeguards rather than
a convergence strategy.

Both stages write a cumulative shift file alongside the relocated catalog. Its
columns are `dx_m dy_m dz_m dt0_s EventID`: x is local east, y is local north,
z follows `coordinates.event_vertical`, and positive `dt0_s` is later. An event
that has never entered a retained relocation has four zeros. The prelocation
file describes the Stage-1 state; the DD file describes the final state. These
plain-unit sidecars are convenient for deformation, convergence, and catalog
comparison analyses without differencing longitude and latitude.

## 8. Physical depth bounds and exact fixed depths

Sparse stations at similar elevation can leave a real shallow/deep ambiguity.
In a locally homogeneous approximation,

```text
T_k ≈ sqrt(horizontal_range_k^2 + (z - station_z_k)^2) / velocity.
```

When all station depths are similar, reflecting `z` about their plane changes
travel times very little. Double differences can preserve this ambiguity while
still resolving a coherent relative structure. A graph cannot create the
missing vertical information; an external physical constraint is appropriate
when events are known not to occur above a surface or mine bench.

### Active no-cross bound

`constraints.depth_bound` imposes a minimum catalog depth. In the default
positive-down convention, a value of `-0.8` km means no event may become
shallower than 800 m elevation.

The bound is enforced inside the Gauss-Newton step. GraphSplit first calculates
a trial update. For any event that would cross, it fixes that iteration's z
update at the boundary and re-solves the coupled x/y/t0 update. The event is
released on a later iteration when its unconstrained direction points back
into the admissible interior. Thus each active-set subproblem uses the ordinary
linearization; there is no discontinuous per-step bounce.

An event that remains on the boundary is unresolved in the outward depth
direction. The boundary is a physical prior, not a measured hypocentral depth.
Interpret boundary concentrations using `depth_constraint_status.csv` and the
bootstrap bound-active fraction.

Do not use `lookup.minimum_depth_km` as a no-cross setting. It only defines the
travel-time grid. Likewise, `travel_time.clamp_to_grid` prevents an immediate
lookup failure but gives zero derivative outside the grid; it is not a model
constraint. A compatible table must contain the physical boundary.

### Explicit reflected Stage-1 restart

When `reflected_prelocation_restart = true`, GraphSplit performs a documented
two-branch search:

1. run an unconstrained Stage-1 pilot;
2. identify selected events on the forbidden side;
3. reflect those depths about the median station-depth plane or a manual plane;
4. rerun Stage 1 with the active physical bound;
5. construct the Stage-2 graph from the bounded solution.

This is intentionally opt-in. The solver records the pilot in
`solver_history.csv` when a restart occurs and marks every reflected serial ID
in `depth_constraint_status.csv`. If the configured mirror plane does not put
an event inside the physical domain, the run stops instead of silently moving
it to the boundary. An automatically built lookup table reserves
`pilot_shallow_margin_km` (10 km by default) on the forbidden side. Table
clamping is disabled for the pilot: if the search exceeds that range, increase
the margin and rebuild rather than accepting a zero out-of-grid depth gradient.

### Exact fixed depth

`constraints.fixed_depth` removes selected z parameters from every solve while
leaving x, y, and relative origin time free. This is the appropriate treatment
for explosions whose surface or bench depth is known independently. It is an
exact equality constraint and does not damage the linearization; it makes the
model smaller.

The constraint can apply to all events, an explicit serial-ID subset, or use a
partial reference catalog to supply different known depths. Do not also pin z
for the same IDs through `[gauge]`; GraphSplit rejects the duplicate constraint.

In uncertainty output, fixed-depth zero variance is conditional on the imposed
depth. For an event active at the one-sided bound, the linearized z variance is
written as `NaN` because a symmetric Gaussian approximation is misleading.
Bootstrap samples remain the preferred depth-stability diagnostic.

## 9. Optional iterated DD graph

Most catalogs need one Stage-1/Stage-2 run. A DD-only second pass is useful when
the initial catalog may have large location errors and the network is sparse.
Those conditions often occur together: Stage 1 may not change the solution much,
while a broad, well-connected first Stage-2 graph can pull together events that
are truly close but appeared distant in the seed catalog. A second pass can then
construct a tighter kNN graph from the improved locations.

First pass:

```toml
[run]
prelocation = true

[graph]
neighbors = 60
maximum_degree = 120
maximum_distance_km = 8.0

[gauge]
zero_mean = "xyzt0_scaled"
constraint_weight = 1.0
```

Second pass:

```toml
[io]
catalog_file = "../pass1/catalog_dd.txt"
restart_shift_file = "../pass1/catalog_dd_dxdydzt0.txt"
output_dir = "pass2"

[run]
prelocation = false

[graph]
neighbors = 30
maximum_degree = 60
maximum_distance_km = 5.0

[gauge]
zero_mean = "origin_time"
constraint_weight = 10.0
```

The catalog and shift file are a pair. The catalog already contains the first
pass's corrected calendar times and locations; the shift file restores the
cumulative internal `t0` values used in the theta prediction. GraphSplit applies
only the newly estimated `t0` increment to the already-corrected calendar, so
the correction is not doubled. Omitting the prior `t0` would make the first
residual of the new DD solve inconsistent even when the locations look nearly
identical, so GraphSplit requires `restart_shift_file` whenever prelocation is
disabled. The numerical graph values above are a starting schedule, not
universal defaults.

## 10. Uncertainty estimates

Uncertainty output is deliberately separate from the four location catalogs.
This keeps `catalog_dd.txt` compatible with DDSync/HypoDD-style workflows and
prevents dozens of diagnostic columns from becoming part of the catalog format.

### Station-phase block bootstrap

The maintained empirical estimate resamples complete station-phase theta files.
For `G` retained groups, a replicate draws `G` groups with replacement. A group
selected twice contributes twice to the robust objective; a group not selected
does not contribute. P and S at the same station remain separate by default.
This is preferable for sparse networks, where dropping a whole station may
reduce the effective geometry to only two stations. Whole-station resampling is
available as a more conservative sensitivity test.

Each replicate starts from the final all-data solution, holds the nominal event
graph and support filtering fixed, and reruns the nonlinear Stage-2 solve. The
fixed graph makes the result interpretable as sensitivity to station-phase
support instead of a mixture of support and graph-selection changes. Starting
at the all-data solution is only an optimizer warm start; it does not constrain
the replicate to remain there.

The wide sample files contain `EventID`, `all_data`, and one column per
replicate. Longitude, latitude, depth, and relative `t0` are separate files.
These samples—not an ellipse—are the primary result, because weak networks can
produce asymmetric, elongated, or multimodal clouds. `NaN` means that the event
lost all resampled support or that the replicate did not converge. Optional
per-replicate catalogs contain only events active in that realization.

`booterrxyz.txt` is a convenience summary in the local east/north/depth frame.
It reports valid-sample counts, central offsets and bounds, and all six unique
covariance terms. Bounds may be central percentiles or mean ± a selected number
of standard deviations. Always inspect sample clouds for important events.
When a physical depth bound is enabled, `bootstrap_depth_bound_status.txt`
reports how many valid realizations ended at the bound for each event. A high
fraction means the empirical depth distribution is truncated by the prior.

### Regularized linearized uncertainty

The scalable alternative freezes the final robust linearization and estimates
the spatial diagonal blocks of

```text
(J' W J + damping + gauge constraints)^-1
```

with randomized matrix-free solves. `linerrxyz.txt` contains x/y/z standard
deviations and covariance terms for filtered IDs. This is much cheaper than
many nonlinear relocations and remains practical for very large catalogs, but
it is conditional on the chosen graph, weights, damping, velocity model, and
linearization. The word “regularized” is important: damping and pins can make
the formal spread small without eliminating real model error.

Neither estimate includes velocity-model uncertainty. The GraphSplit-only
bootstrap also conditions on DDSync's theta estimates. A complete end-to-end
bootstrap would start from the original differential-time observations and
rerun both DDSync and GraphSplit.

## 11. Experimental bias workflow

`experimental.bias.enabled = true` writes `theta_bias_report.csv`. For each
station–phase group with enough observations, it robustly fits a no-intercept
linear spatial residual field and reports the before/after RMS. A row is marked
applicable only when it exceeds `minimum_improvement_fraction`.

Nothing is applied during the scan run. To test a reviewed report, set
`experimental.bias.apply_model_file` in a later run. This explicit two-step
design prevents an exploratory correction from silently changing the primary
solution.

## 12. Reading the diagnostics

Check `solver_history.csv` for decreasing robust RMS and spatial steps. A PCG
warning means the outer step used the best available inner iterate, not that the
entire run necessarily failed. Repeated warnings usually indicate a weak graph,
an overly tight inner tolerance, a poor seed, or damping that is too small.

`catalog_dd_graphmeta.csv` distinguishes geometric graph degree from retained
DD pair degree and raw observation count. Events missing from
`catalog_dd_filt.txt` remain in the full catalog unchanged or weakly constrained
but did not participate in the retained DD system.

`depth_constraint_status.csv` identifies the events in each depth-constraint
scope, their imposed depth, reflected-restart status, active-set hit counts,
and whether their final Stage-1 or Stage-2 solution is on the bound. Keep this
sidecar with any constrained catalog so a fixed or boundary depth is never
mistaken for unconstrained resolution.

## 13. Reproducibility checklist

Archive the TOML, input and relocated catalogs, both relocation shift files,
station and velocity files, DDSync output, native table header/model file,
`run_summary.toml`, graph metadata, and solver history. The serial ID is the
join key across all of them.
