# Access trails on the 3 m surface: 845 Avonside

These are three trail designs for the ridge south of Jacob's Creek, the steep spur that carries
the main access route down to Eva's pond (P981). All three were routed on the 3 m bare-earth
surface from this package. They use the same least-cost router, whose limits change with the
machine or the rider:

- a cap on grade;
- the earthworks needed to cut a level tread into the hillside;
- a cost for every switchback, with a limit on how steep a hillside a turning platform may sit on;
- clearance from creeks and from the title boundary.

The router is in [`examples/avonside_trails/trail_routing.py`](../examples/avonside_trails/trail_routing.py).
The peg-out tables and GPX files are in [`examples/avonside_trails/trails/`](../examples/avonside_trails/trails/).

**The ground sets the shape.** Between Jacob's Creek and the southern boundary the spur is 60–100 m
wide. It falls about 190 m, on a hillside of typically 45–55% that reaches 80% on the faces above
the creek. Any line that keeps a modest grade on ground like that has to zig-zag. What a design can
choose is how wide the tread is, how steep it may get, and how much earth each turn needs.

## Design 2: machine-built network (current)

![Trail network](trails/avonside_trail_network.png)

*The network as designed:*
- *The trunk (T1–T22) leaves P1141 and follows the Jacob's/south-creek divide down to a junction at
  1049 m.*
- *The north trail (N1–N16) goes via P1010 and the north side of Jacob's Creek to P962.*
- *The south trail (S1–S13) leaves the north trail at N2 and goes via W1002 to Eva's pond.*
- *Eva's direct (E1–E3) runs from S10 straight to the pond.*
- *All grades are 15% or less. Creeks are crossed only at the ponds and the weir. Every route keeps
  at least 4.5 m from the boundary and from creek cells.*

It is sized for a 1–1.2 t electric mini excavator, such as the Bobcat E10e: 0.71 m wide with its
tracks retracted, 1.1 m with them extended, 2.79 m long travelling, with a 2.15 m minimum turning
radius. The design dimensions follow from that machine:

- a 1.2 m full-bench tread;
- 4.5 m level landings, twice the minimum turning radius;
- a 15% grade cap, about 8.5°, well inside the slope limits in the operator manuals.

| segment | length | landings | notes |
|---|---|---|---|
| trunk T1–T22, P1141 → junction | ~1.16 km | 22 | legs median 56 m, mostly 30–70 m, on the ridge |
| north N1–N16, junction → P1010 → P962 | ~0.98 km | 16 | legs 18–64 m on the narrow crest, longer below P1010 |
| south S1–S13, N2 → W1002 → Eva's pond | ~0.70 km | 13 | shares the first ~100 m with the north trail, to N2 |
| Eva's direct E1–E3, S10 → Eva's pond | ~0.21 km | 3 | E2 on the 1002 m swale line |
| **total** | **~3.1 km** | **54** | earthworks ≈ 1,470 m³ bench + 580 m³ landings |

Lengths are measured on the smoothed lines.

Two findings shaped this layout.

- **The trails cannot split at the junction.** Below it, the north trail's zig-zags fill the crest,
  and they need the south-facing ground to reach P1010. Leaving the trunk earlier was tested at every
  landing from T12 to T22, and every option crossed the north trail. So the two trails share about
  100 m and part at N2.
- **No vehicle can use this ridge.** A 2.5 m vehicle bench whose turns sit on hillside of 40% or less
  has no route up to a 25% cap. A wider machine cannot reach Eva's pond this way.

The landings sit wholly in cut, so there is no fill under the machine. Where they fall on a planned
contour-swale level, the swale bank top becomes the landing: at T20 (1060 m), N13 (1002 m),
N15 (981 m) and E2 (1002 m), and at the start, P1141 (1141 m).

### Two switchbacks in detail

![T22 switchback detail](trails/avonside_switchback_T22.png)

*T22, the last trunk turn above the junction:*
- *It sits on 52% hillside, with 15% grade in and 9% out.*
- *The landing is 4.5 m across and level at 1051.5 m. It takes about 27 m³ of digging in its
  immediate surround.*
- *8 m before the landing the tread is in 1.15 m of cut. Within 25 m it reaches 2.25 m, because T21
  is only about 7 m away and the two legs nearly merge.*
- *These two turns are better built as one.*

![S10 switchback detail](trails/avonside_switchback_S10.png)

*S10, the south-trail turn where Eva's direct leaves:*
- *It sits on 34% hillside, with 15% grade in and 10% out.*
- *The landing is level at 1008.9 m and takes about 15 m³ of digging. The tread is in about 1.1 m
  of cut 8 m before the turn.*
- *It is a much cleaner turn than T22.*

Each sheet is built the same way:
- **Ground:** the smoothed 3 m surface resampled to 0.25 m.
- **Tread:** set at the ground level of its lower edge, which makes it a full bench, then lowered
  wherever needed so it never drops more than 15%.
- **Landings:** level with the lowest point on their rim, so they sit wholly in cut.
- **Cut faces:** 1.5 V : 1 H. That is an assumption to test in this sand. If the faces slump,
  flatter faces mean more digging.
- **Excavator:** a block model at the E10e's published size.

## Design 3: mountain-bike singletrack, 30 cm at up to 20%

![MTB singletrack](trails/avonside_mtb_trail.png)

*A 30 cm singletrack, one line from P1141 to Eva's pond:*
- *About 1.28 km with 11 turns, B1–B11. Legs run 75–150 m.*
- *Grades: median 11.9%, maximum 20%. About a fifth of the length is steeper than 15%.*
- *It drops the same 157 m as the machine route over the same descent in 69% of the distance.*
- *B4 and B7 sit on the 1100 m and 1060 m swale levels.*

**It is about a seventeenth of the digging.** The singletrack needs about 40 m³ of bench and 38 m³
for its 3 m turn platforms, about 80 m³ in all. The machine route over the same descent needs about
1,360 m³: P1141 → junction → N2 → S10 → Eva's direct, ~1.86 km with 35 landings. Bench cut grows with
the square of tread width, so a 30 cm tread moves about a sixteenth as much earth per metre as
1.2 m. It is a hand-tool job.

Where it needs care:
- **Steep turn sites:** the turns at B1 and B7 sit on 58–60% hillside. They want rock or log
  armouring on the outside edge.
- **Water on the steep pitches:** the stretches above 15% need a grade reversal every 10–15 m.
  Without them they will carry water.

The design is reproducible: `python examples/avonside_trails/design3_mtb.py`.

## Design 1: first zig-zag from the top farm (superseded)

![Design 1](trails/avonside_trail_design1_jacobs_ridge.png)

*The first pass ran from the top-farm edge, at E654101 N5966469 and 1171 m, to Eva's pond, a fall
of 186 m.*
- *With an 18% cap: ~1.6 km and 19 landings.*
- *With a 15% cap: ~2.4 km and 32 landings.*
- *With a 12% cap there was no route at all, once landings were limited to hillside of 55% or less.*

*It was superseded by design 2, which starts at P1141 and splits into branches.*

## What these designs rest on, and what they do not

- **The 3 m bare-earth grid.** It has a median of 4 ground returns per cell. Slopes and cut depths
  are good to the metre, not the centimetre. Find each landing with GPS (phone accuracy, a few
  metres). Then set each leg between landings with a clinometer at its design grade. On 50% ground,
  1 m sideways is half a metre up or down.
- **Coordinates.** Positions are MGA zone 55. Latitude and longitude come from GRS80 transverse
  Mercator, Krüger series. The GDA94 vs GDA2020 shift of about 1.8 m is smaller than phone-GPS error.
- **Earthwork volumes.** They are estimates for a full bench with a 1.5 V : 1 H cut face, from the
  smoothed surface. Flatter faces in loose sand increase them.
- **The 0.8 ha creek threshold.** It is a choice. Smaller drainage lines still cross the trails and
  need a dip or a culvert where they do.
- **What is scripted.** Design 3 is a script in this repository. Designs 1 and 2 and the
  switchback sheets were built interactively with the same router. Their outputs are here, with the
  parameters stated above, but not yet as scripts.
