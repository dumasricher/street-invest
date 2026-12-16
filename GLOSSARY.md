# street-invest

Does permanently pedestrianizing a street in Montreal change investment in the buildings around it? Investment is measured with building permits.

## Treatment

**Pedestrianization project**:
One entry of the City's 2017 pedestrian-street catalog: a named stretch of street closed to motor traffic.
_Avoid_: pedestrian street, car-free street

**Permanent project**:
A project closed year-round, either from the start or after a temporary pilot ("temporary-to-permanent"). This is the project's treatment.
_Avoid_: pedestrian mall

**Seasonal project**:
A project closed only in some seasons, usually every summer. It is not treatment and is not studied; it only keeps nearby addresses out of the control pool.
_Avoid_: temporary project (ambiguous with temporary-to-permanent pilots)

**Treated segment**:
A street segment that is part of a permanent project with a known catalog year.
_Avoid_: pedestrianized block

**Cohort**:
The first year a treated segment, or a treated address, is pedestrianized, including a temporary pilot year.
_Avoid_: treatment date, vintage

## Units and samples

**Street segment**:
One geobase centreline segment between two intersections, the City's street-block unit.
_Avoid_: block, street

**Address**:
One City address point, the building-level unit to which permits are matched.
_Avoid_: lot, property, building

**Treated address**:
An address within 50 m of a treated segment whose cohort is 2004–2017.
_Avoid_: exposed address

**Treatment zone**:
The area within 50 m of a treated segment. An address inside it is a treated address.
_Avoid_: buffer, catchment

**Exclusion ring**:
The area 50–200 m from any pedestrianization project. Its addresses are neither treated nor controls.
_Avoid_: spillover zone, donut

**Cohort group**:
A bin of cohorts used for display: before 2000, 2004–09, 2010–13, 2014–15, 2016–17, year unknown.

**Candidate control**:
An address with no pedestrianization project of either type within 200 m, in a borough that has treated addresses.

**Matched address sample**:
The treated addresses and the candidate controls matched to them (3 to 1) on the location score that the headline event study uses. It is the reference sample for descriptive statistics.
_Avoid_: estimation sample, analysis sample (unless the sample is named)

**Location score**:
A street segment's estimated resemblance to a permanent pedestrianized segment, judged by a CNN only from maps of its surroundings before treatment. Each address carries its segment's score, and the matched address sample is matched on it.
_Avoid_: propensity score (the dropped logit matching), activation score

**Building use**:
An address's use, read from the building type on its permits issued before the first cohort: residential, business, mixed, or other. It defines the residential and business subsamples.
_Avoid_: land use, zoning

**Use band**:
A map layer counting, in each cell, the buildings of one use (commercial, mixed, industrial, institutional, or residential) as their 2000–2003 permits describe them, mixed taking precedence over commercial, then industrial, institutional, residential. It feeds the location score, never the subsamples.
_Avoid_: building use (the address-level label), business density

## Outcomes

**Renovation permit**:
A transformation permit (type `TR`), the headline outcome.
_Avoid_: improvement permit

**Stylized fact**:
A descriptive regularity in the data, shown before any regression, that motivates or constrains the design.
_Avoid_: stylistic fact
