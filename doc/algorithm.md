# pyaxis algorithm

This document describes how pyaxis calculates the invariant reference point
(IVP) of a radio telescope from a terrestrial local tie survey. The code is in
`LINZ/Geodetic/AxisAdjustment.py`. It is a plugin to the least squares network
adjustment in
[python-linz-adjustment](https://github.com/linz/python-linz-adjustment)
(`LINZ.Geodetic.Adjustment`), which does the network adjustment itself: it reads
the observations, forms the observation equations, solves them, and writes the
listing, coordinate and SINEX files.

## The survey

The radio telescope dish is assumed to be on a mount that rotates around a vertical azimuth axis.  On the mount is an approximately horizontal elevation axis that the dish rotates around.  Targets may be placed on the dish or the mount. 

The survey observes fixed control marks (including GNSS marks) and targets fixed to the telescope antenna. The antenna is turned to a number of positions (stops) by rotating about one of
its axes at a time.  

The set of stops formed by rotating about an axis is called an arc. There are
two kinds of arc:

- an **azimuth arc** turns the antenna about the primary (azimuth) axis, which
  is close to vertical; targets can be on the dish or the mount.
- an **elevation arc** turns it about the secondary (elevation) axis, which is
  close to horizontal; it uses only targets on the dish.

The antenna stops at a series of orientations around each arc, and some or
all of the targets are observed at each stop to determine their position relative to the control network. Each target at each stop of each arc is considered a separate mark in the survey and given a 
different code in the survey data set.  The code identifies the target, the arc, and the stop 
using a defined encoding (the encoding scheme is configurable and defined in the adjustment configuration file).  This is illustrated in the diagram below.

<img src="diagrams/targets.png" alt="Target mark codes" width="760">

The diagram shows two targets, `1` and `2`, at four stops, `01` to `04`, on an
azimuth arc `X` and an elevation arc `Y`. On each arc both targets turn
through the same angle between stops. The code `03X1` is target `1` at stop
`03` on arc `X`. The stop codes are shared by all the targets on an arc, so
the marks `03X1` and `03X2` were observed with the antenna in the same
orientation.

The regular expression `axis_target_re` defines this naming. It must have
the named groups `angle`, `arc` and `target`. The `antenna_arcs` option
assigns arcs to antennae, so one survey can include several telescopes. Each
antenna is named by its `antenna_arcs` code, and that name is used for the
IVP station in the outputs. Marks that do not match the regular expression,
or whose arc is not listed in `antenna_arcs`, are treated as ordinary
control marks. The example configuration uses
`(?P<angle>\d\d)(?P<arc>[A-Z])(?P<target>\d)`, matching codes such as
`03X1`.

### Example target encoding

The regular expression is a Python regular expression. The named groups can
be in any order and can match any number of characters, so codes can be
longer than four characters and include separators. Some examples:

| Code | `axis_target_re` | Target | Arc | Stop (`angle`) |
| --- | --- | --- | --- | --- |
| `03X1` | `(?P<angle>\d\d)(?P<arc>[A-Z])(?P<target>\d)` | `1` | `X` | `03` |
| `RT12-BX05` | `RT12-(?P<target>[A-Z])(?P<arc>[A-Z])(?P<angle>\d\d)` | `B` | `X` | `05` |
| `AZ1_135_P2` | `(?P<arc>(AZ\|EL)\d)_(?P<angle>\d{3})_(?P<target>P\d+)` | `P2` | `AZ1` | `135` |

In the second example the fixed prefix `RT12-` identifies the telescope, so
control marks are unlikely to match. In the third example the arcs are named
`AZ1`, `AZ2`, `EL1` and so on, which would be listed in `antenna_arcs`, for
example `antenna_arcs RT12 AZ1 AZ2 EL1 EL2`. The arc names only identify the
arcs: whether an arc is an azimuth or elevation arc is worked out from the
target positions (see phase 2). The stop code is only a label, so it can be
the nominal angle of the antenna, as here, or a sequence number. It must be
the same for all the targets observed at that stop.

The whole code must match the expression, so the first example matches
`03X1` but not `03X12` or `03X1B`.

**Use a pattern that distinguishes the targets from the control marks.** Any
station whose code matches the pattern, with an arc listed in
`antenna_arcs`, is assumed to be a target. There is nothing else in the data
to mark a station as a control mark or a target. With the first example and
arcs `A` to `D`, a control mark named `10A2` would be treated as target `2`
at stop `10` on arc `A`. A distinctive prefix, as in the second example,
makes this unlikely.

## Antenna model

The purpose of the survey is to precisely locate the IVP of the antenna, which
is the point on the azimuth axis closest to the elevation axis, at the
foot of the common perpendicular of the two axes.

<img src="diagrams/geometry.png" alt="Antenna geometry" width="760">

The diagram shows the path of a 
target on the antenna during an azimuth arc (left) and during an elevation arc (right). For clarity the dish
is drawn with its centre on the elevation axis, opposite the IVP, but this need
not be the case. The lower part of
the diagram looks along each rotation axis. It shows how the angle of a target
is measured: the antenna's reference direction is turned by the orientation φ
from a fixed zero, and the target is at the target angle θ from that
reference direction.  The reference direction is a construct used in the adjustment
calculation; it does not correspond to any physical part of the dish.  
The antenna model has the following parameters:

- the **azimuth axis**: its direction and the IVP coordinates. The axis frame
  is *u*, *v*, *w*, where *w* is the direction of the axis and *u* is
  initially the cross product of north and *w*, which is close to east.
- the **elevation axis**: its **offset** *e* from the azimuth axis along the
  common perpendicular, and its **non-orthogonality** α. α is the angle
  between the elevation axis and the plane perpendicular to the azimuth axis.
- the **azimuth angle** ψ of the antenna during each elevation arc.
- each **target**, in polar coordinates about the axis it turns around:
  radius *r*, offset *h* along the axis, and angle θ around it. A target on
  azimuth arcs is treated as a different target from one on elevation arcs,
  even if it has the same name. 
- an **orientation** angle φ for each stop on each arc. This is the angle of
  the antenna's reference direction from the fixed zero direction of the
  axis frame: *u* of the azimuth axis for azimuth arcs, and the common
  perpendicular for elevation arcs. The target angle θ is measured from the
  reference direction and is the same at every stop, so the target is at
  angle φ + θ from the fixed zero.


## Phases of the adjustment

The adjustment runs in three phases:
- calculate the coordinates of each target location (on each arc/stop) independently, using a conventional least squares calculation (unconstrained adjustment)
- use the station encoding to identify arcs and stops, and use the calculated positions to form an initial estimate of the antenna model parameters
- run an iterative least squares adjustment in terms of the antenna model parameters and control point coordinates (constrained adjustment).  This determines the best fitting antenna model parameters, which include the required IVP coordinates relative to the control network.

The phases are shown in the diagram below:

<img src="diagrams/workflow.png" alt="Workflow" width="420">

`AxisAdjustment.calculateSolution` replaces the normal calculation of the
adjustment with three phases. If no antenna target marks are found, it reports
this after phase 1 and the result is an ordinary network adjustment.

## Formulation of observation equations for targets

In the constrained adjustment the observation equations for targets are defined in terms of the
antenna model parameters rather than simply their X,Y,Z coordinates.

The equations are constructed differently for elevation and azimuth arcs, but the steps are
similar.  The equations are built starting from the target's position in polar coordinates.  Then each applicable rotation is applied to these equations, and the partial derivatives with respect to the rotation angle are added to the set of equations.  Finally, the IVP coordinates are added to define the final location and set of partial derivatives used in
the least squares solution.

This is illustrated below.  In the following description, names in `code` font refer to pertinent
objects in the Python code.  The formulation of observation equations is in `TargetMark.calculateXyz`:

<img src="diagrams/transform.png" alt="Calculating a target mark position" width="760">

1. The target starts at (*r*, 0, *h*) in the frame of its rotation axis
   (`TargetParams.getXYZ`), and is rotated by its angle θ<sub>t</sub> about
   the axis.
2. It is rotated by the orientation φ<sub>k</sub> of the antenna at that
   stop (`Orientation`, an `AngleParam`).
3. Then:
   - **On an azimuth arc**, the position is converted from the azimuth axis
     frame to geocentric XYZ: **x** = **A**<sup>T</sup>**uvw** + **c**,
     where the rows of **A** are the axes *u*, *v*, *w* and **c** is the IVP
     (`AxisParams.apply`).
   - **On an elevation arc** (`ElevationArcParams`), the elevation axis
     frame is first converted to the azimuth axis frame
     (`ElevationAxisParams.apply`):
     - the axes are swapped so the elevation axis lies along the azimuth
       axis frame's *v* axis
     - the frame is rotated by α about *u*
     - the axis offset *e* is added along *u*

     The result is then rotated by ψ<sub>a</sub> about *w*, the azimuth of
     the antenna during that arc, and converted to XYZ with the same
     azimuth axis parameters.

Each step can also add its partial derivatives to a 3 × *n* matrix of
observation equations. This gives the derivatives of the mark's XYZ
coordinates with respect to every parameter. 

The parameters are increments to the current values, and each object has an
update function that applies the increment after each iteration. Rotation
parameters are small rotations: U and V rotate the azimuth axis about *u* and
*v*, and the angle parameters rotate about *w*.

## Implementation details

### Defining the antennae

Before phase 1, `defineAntennae` matches the code of every station used in the
observations against `axis_target_re`. Each matching mark is added to an
antenna, arc and target as a `TargetMark`. Every target gets a
`TargetCalibration`, taken from the `target_calibration` options. Targets that
are not listed get a fixed calibration of zero.

Prism calibrations are applied to slope distances (SD). If a target with a
calibration is also observed with horizontal distances (for example from
`csvhor` files), the adjustment stops with an error, as the calibration cannot
be applied to them.

### Phase 1: unconstrained network adjustment

The network is adjusted with every control mark and target mark as a free
station with its own XYZ coordinates. Fixed prism calibrations are added to
the slope distances to the targets (`updateObservationEquation`). This needs
enough observations to locate every target mark in three dimensions.

The `skip_phase1_adjustment` option skips this phase. Phase 2 then uses the
input coordinates of the target marks.

### Phase 2: estimating the antenna parameters

<img src="diagrams/phase2.png" alt="Phase 2" width="760">

Phase 2 (`Antenna.setup`) calculates initial values of the antenna parameters
from the phase 1 coordinates of the target marks. It is not a rigorous
adjustment. Each fit is an unweighted least squares fit to the mark
coordinates, which ignores their errors and correlations. It works in three
stages.

**Each target on each arc** (`Target.setup`). The target needs at least three
marks. These steps give initial values:

- The two marks furthest apart, and the mark furthest from the line between
  them, define a plane. The plane's normal is the rotation axis *w*.
- The circle through the three marks is centred where the perpendicular
  bisectors of two of its chords meet.
- *u* points from the centre to the first mark (ordered by angle code).
- Each mark's angle is atan2(*v*, *u*), and the radius is the mean distance
  of the marks from the axis.

A least squares fit then refines the axis direction (2 parameters), the centre
(3), the radius, and one angle per mark. The offset along the axis is not
estimated, as it cannot be separated from the centre.

**Each arc** (`Arc.setup`). This combines the circles of the targets on one
arc into one rotation axis:

- The axis direction is the sum of the target axis directions, weighted by
  the target radii and given consistent signs. It is made to point upwards.
- The arc is classified as an **azimuth arc** if the axis is within about 45°
  of the vertical (*w* · up > 0.7). Otherwise it is an elevation arc.
- The centre starts as the centre of the lowest target. It is moved across
  the axis by the mean offset of the target centres, and the listing reports
  each target centre's offset from the axis.
- Each target is aligned to the arc axes (`Target.alignAxes`). This reverses
  its angles if its axis points the other way, sets its offset along the axis,
  and adds the angle of its *u* axis to its target angle.
- The orientation angles are merged (`Target.mergeOrientations`), so that
  all marks with the same angle code on the arc share one orientation. Targets
  are merged in order of the number of orientations they share with those
  already merged. The mean angle difference over the common orientations
  (allowing for wrapping through 360°) is moved into the target angle.

A least squares fit then refines the arc axis direction and centre, the
radius, offset and angle of each target, and each orientation angle. The first
target keeps its offset and angle, to remove the ambiguity between those, the
centre and the orientation angles.

**The antenna**. This combines all the arcs of one antenna:

- It needs at least one azimuth arc and one elevation arc.
- **Elevation arcs**: arcs are combined in order of the number of targets they
  share with the arcs already combined. An arc's axis direction is ambiguous,
  so its target positions are compared with the common targets both ways round
  (`Arc.mergeTargetParams` with `reverse`). The arc's axes are reversed if that
  fits better. The arc then uses the common parameters for targets of the same
  name. Its orientations are shifted by the mean difference in target angle,
  and its centre is moved along the axis by the mean difference in target
  offset. The listing reports the largest difference between the arc's targets
  and the common ones.
- **Azimuth axis**: the mean direction and centre of the azimuth arc axes. Its
  *u* axis is the cross product of north and *w*.
- **Elevation axis**: for each elevation arc, `AxisParams.nearestPoint` finds
  the closest points of the azimuth axis and the arc's axis. From these it
  calculates:
  - the offset *e* along the common perpendicular
  - the azimuth ψ of the common perpendicular
  - the non-orthogonality α

  The elevation target offsets are moved to measure from the closest point,
  and the arc's orientations are rotated to measure from the common
  perpendicular. The IVP is the mean of the closest points on the azimuth
  axis, and *e* and α are the means over the elevation arcs.
- **Azimuth arcs**: each is aligned to the common azimuth axes through the IVP,
  and its targets are merged in the same way as the elevation arcs.
- A final least squares fit to all the target marks of the antenna uses the
  full antenna model and the same parameters as phase 3 (see below).
- The IVP is added to the network as a station named after the antenna, or
  updated if the station already exists.

Each least squares fit (`TargetMarkAdjustment.solve`) is a Gauss-Newton
iteration. It forms the observation equations from the model above, using the
mark coordinates as observations, and solves them with `numpy.linalg.lstsq`.
It stops when the largest change in a coordinate residual between iterations
is less than `axis_convergence` (default 0.00001 m), or after
`axis_max_iterations` iterations (default 10). It also stops if a parameter is
not used by any observation, or if the equations are singular. The largest
coordinate residual is reported. If an antenna's final fit does not converge,
the adjustment stops with an error.

### Phase 3: constrained network adjustment

First the phase 1 coordinates of the target marks are saved, for the target
offset CSV file. Phase 3 then adjusts the network again, with the target marks
constrained to lie on the antenna model:

- `setupParameters` adds the antenna parameters and the calculated prism
  calibrations to the network adjustment's parameters.
- `setupStationCoordMapping` replaces each target mark's coordinate
  parameters with a mapping to the antenna parameters. It uses the mark's
  model coordinates and the non-zero columns of its 3 × *n* derivative matrix.
  Observations to target marks are therefore expressed directly in terms of
  the antenna parameters.
- The IVP station is mapped to the IVP coordinate parameters. This gives it a
  covariance, so it can be written to the coordinate and SINEX files with the
  other stations.
- For each calculated prism calibration, the slope distances to that target
  get a coefficient of −1 for the calibration parameter, as well as the
  current correction.

The control mark coordinates are adjusted as usual. The network adjustment
iterates until it converges (`convergence_tolerance`, `max_iterations`),
updating the antenna parameters after each iteration with the parameter
update functions.

The parameters for each antenna are:

| Parameter | Count |
| --- | --- |
| Azimuth axis direction (rotations U, V) | 2 |
| IVP (X, Y, Z) | 3 |
| Elevation axis offset *e* and non-orthogonality α | 2 |
| Azimuth ψ of each elevation arc | 1 per elevation arc |
| Target radius *r* and offset *h* | 2 per target |
| Target angle θ | 1 per target, except the first azimuth target and the first elevation target |
| Orientation angle φ | 1 per angle code per arc |

The first target of each axis type has no angle parameter, because a common
rotation of the target angles cannot be separated from the orientation angles.

## Outputs

When the adjustment has completed, the plugin adds these to the listing file:

- **Target calibrations**: each prism calibration and its standard error, if
  any calibration is calculated or non-zero.
- For each antenna:
  - **IVP**: the X, Y and Z coordinates and their standard errors.
  - **Azimuth axis deflection**: the east and north components of the axis
    direction from the geodetic vertical at the IVP, in seconds of arc, with
    their standard errors. The mean deflection of the vertical of the target
    marks is shown for comparison.
  - **Elevation axis configuration**: the offset *e* and the non-orthogonality
    α in seconds of arc, with their standard errors. If *e* is negative, the
    signs of both are changed so that the offset is reported as positive.
  - **Correlations** between these seven values.

  The standard errors come from the parameter covariance, scaled by the
  square of the standard error of unit weight.

The network adjustment writes its usual outputs. These include the IVP of each
antenna as a station, so the IVP can be included in the coordinate file and in
the SINEX file (`sinex_output_file`).

The `target_adjustment_csv_file` option writes the east, north and up
differences of each target mark between phase 3 and phase 1, which shows how
well the marks fit the antenna model. Phase 1 uses the input prism
calibrations, so the differences are only valid if phase 3 does not change the
calibrations. If any calculated calibration changes by more than 0.0001 m, the
file is not written. The listing then gives the calibration values to use in
the configuration so that the file can be written.

## Assumptions and limitations

- The primary axis is close to vertical. Arcs are classified by the angle of
  their axis from the vertical, and the azimuth axis frame is built using
  north. A telescope with a horizontal primary axis would need changes to this.
- Every target mark must be located in three dimensions by the phase 1
  observations, and each target needs at least three marks on an arc.
- Arcs of the same type must share targets, and targets on an arc must share
  orientation codes, so that their parameters can be combined.
- Phase 2 only provides starting values. It treats the phase 1 coordinates as
  uncorrelated and equally weighted, and the rigorous result comes from
  phase 3.
- Prism calibrations are applied only to slope distances.
