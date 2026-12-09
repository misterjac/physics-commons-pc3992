# Absolute clock comparison with two calibrated reversals

## Epoch and identifiable quantities

Specify the rate and simultaneity convention first. For example realize a stated geocentric coordinate timescale at optical reference planes A and B, and report Δ(t₀)=B(t₀)−A(t₀) at the coordinate midpoint of a fixed observing window. With time stamps corrected to a common epoch, half the difference between the two directed time-of-flight observations equals Δ plus half the differential propagation and terminal delays. Write the two directed observations as

    m_AB = Δ + d_AB + t_A + r_B,      m_BA = −Δ + d_BA + t_B + r_A.

Here t and r are signed transmit and receive delays referred to a declared optical reference plane. Thus the epoch contamination contains (d_AB−d_BA)/2 and [(t_A−r_A)−(t_B−r_B)]/2. Calibrate optical carrier/group delay, epoch/pulse indexing and the electrical event latch to these reference planes. Correct for motion, nonreciprocity induced by asynchronous sampling, and clock evolution between exchanges. If a propagation effect remains unchanged by all the implemented reversals its residual belongs in the common calibration. [Two-way comb comparison and calibration](https://www.nist.gov/publications/femtosecond-optical-two-way-time-frequency-transfer-presence-motion)

Suppose two locally implemented binary switches can reverse a terminal path imbalance (s) and an optical channel assignment (r). The four possible readings have the unique pointwise expansion

    y_sr(t)=Δ(t)+b(t)+s f(t)+r g(t)+sr h(t)+noise.

This is the four-state Walsh expansion. Its interpretation as a *calibration* requires validating what the physical switches reverse. Examples are exchanging the calibrated transmit/receive delay arms at both stations while holding the clock planes fixed, and swapping the optical channels assigned to the two propagation directions. The sr term permits interaction. Coupler delays, known Sagnac corrections and stationary path asymmetries can have a common component. A new constant delay in every switch state is inseparable from a new epoch. In fact (Δ,b) and (Δ+λ,b−λ) have the same complete observation law; loop closures between multiple paths only see contrasts. If independent common-mode calibration guarantees only b∈[l,u], the noiseless minimax radius for Δ at a known common reading is exactly (u−l)/2. Two endpoint possibilities prove the lower bound and subtracting the interval midpoint achieves it. Time deviation is invariant under addition of a constant and supplies no finite bound on this radius.

## Shortest balanced four-state schedule

Use N equal, regularly spaced exposures indexed j=0,…,N−1. For the plain unweighted mean to cancel arbitrary separate quadratic drifts in f,g,h one needs and suffices that each of the four label classes have the same sums of 1, j and j². This equivalence follows by inverting the four-character Hadamard matrix on each time moment. Integrating a quadratic over equally wide slots adds the same constant to its quadratic moment. This result also applies to equal common observation windows inside each slot. Shortening a different subset of some exposures generally invalidates these unweighted identities.

**The minimum N is 24.** Divisibility of counts requires 4|N. For N=4,12,20 the first moment fails divisibility by four. For N=8 there is no pair with the target sum and square sum. For N=16 the only possible four-element groups are {1,7,8,14} and {2,4,11,13}; they cannot cover sixteen times. These short lists are exhaustively reproducible by the elementary recurrence below. At N=24 each group needs six indices of sum 69 and squared sum 1081. One partition is

    {0,8,10,12,17,22}      {1,6,11,13,15,23}
    {2,4,9,16,18,20}       {3,5,7,14,19,21}.

To verify exhaustion generate sets from {0,…,e−1} with size k and moments S,Q. Include the solutions at (e−1,k,S,Q) and the unions with {e−1} of solutions at (e−1,k−1,S−e+1,Q−(e−1)²). Stop at k=0 with the empty set only when S=Q=0. Enumerating possible classes gives 24 candidate groups at N=24 and only one unlabelled partition. Cover enumeration always includes the first uncovered index in the next group, eliminating group permutations. A separate computation based on combinations gives the same answer. Over all assignments of the four labels to bit pairs the minimum number of individual switch flips including return to the start is 28. A minimizing order, encoded as 0=(+,+), 1=(+,−), 2=(−,+), 3=(−,−), is

    012323130201013120232301

The 24-slot minimality concerns equal exposures, consecutive equally spaced times, an unweighted mean and independent quadratic drifts in all three nonconstant characters. Other designs with fitted weights have different minima.

For general polynomial degree d an explicit scalable family uses N=2^m and two bit masks S,R; s_j=(−1)^popcount(j&S) and similarly for r. The generating polynomial for a mask V factors as ∏_i (1+(−1)^V_i z^(2^i)), so it has a zero at z=1 of order |V|. The first d+1 moments vanish exactly when |V|≥d+1. Apply this to S,R,S xor R. Their weights sum to at most 2m. Conversely, write n=d+1 and choose floor(n/2), ceil(n/2), ceil(n/2) bit positions of the three column types (1,0),(0,1),(1,1). This attains m=ceil(3n/2). It is the shortest design *in this Walsh-mask family*. In particular its quadratic design needs 32 slots, while the unrestricted design above achieves 24.

## Estimating the common epoch at a specified instant

The unweighted balanced mean returns the average common term over the window; a quadratic clock drift can move that average away from the midpoint value. Let X have twelve columns from (1,s,r,sr) multiplied by the measured exposure averages of (1,t,t²), in centered coordinates normalized by the window duration. Apply known common corrections to the raw data. When X has full column rank, the midpoint estimate of Δ+b is wᵀy where

    w = Σ⁻¹ X (Xᵀ Σ⁻¹ X)⁻¹ e₁.

Σ is the actual covariance matrix of the slot data. The equality Xᵀw=e₁ gives unbiasedness on the entire model; minimizing wᵀΣw over this constraint gives the formula. When the covariance is measured on separate runs or estimated, document its uncertainty. For unit independent slot noise, 24 contiguous exposures and the schedule above, the standard deviation of this midpoint estimate is 0.34773079 times the single-slot standard deviation. At within-run lag-one correlation .55 with exponential covariance it is 0.567969. With missing data all slot times and exposure widths retain their physical values; refit after checking rank. Selection of data must be independent of the timing residual or modeled explicitly.

For center t_i and normalized exposure width e the three time moments are (1,t_i,t_i²+e²/12). If the four polynomial coefficient functions have third physical-time derivatives bounded by M₀,M_s,M_r,M_sr, the weighted Taylor remainder is bounded by

    window³ (M₀+M_s+M_r+M_sr) Σ_i |w_i| average_slot_i(|t|³)/6.

For 24 full exposures the dimensionless prefactor is 0.00346479. A 10,000 s run needing a .06 fs deterministic bound thus requires the sum of derivative bounds to be at most about 1.73×10⁻¹¹ fs/s³, verified independently. The correction for averaging width assumes uniform exposure; actual nonuniform gating calls for moment integrals over recorded acquisition times.

## External calibration and example budget

For absolute inference, at deployment measure the actual differential reference-plane delays (including unexchanged routing, switches and relocking) against traceable injected optical events, bracket the run, and bound calibration transport/drift. Calibrate wavelength/dispersion and polarization on the deployed paths and measure the remaining common nonreciprocity independently of the epoch estimate. A reciprocal round-trip measurement of the sum d_AB+d_BA alone cannot determine its difference. Survey station reference planes, the actual route, local Earth orientation and endpoint velocities in the chosen coordinate convention. Record atmospherics or fibre-motion and direction-dependent path differences, timing of opposite exchanges, time tags, covariance between standards, dead time, and out-of-loop comparisons. Evaluate all propagation terms to the sub-femtosecond budget of this specific link. The cited relativistic treatment derives useful leading terms and has a coarser original truncation target. [Geršl, Delva and Wolf](https://doi.org/10.1088/0026-1394/52/4/552)

For a co-rotating route the leading signed one-way Sagnac contribution is Ω·∫r×dr/c², with sign chosen to match the propagation direction. The difference between two routes of the same endpoints is 2Ω·δA/c². An allocation of 0.12 fs allows projected loop-area uncertainty about 73,950 m², or about 0.654 m mean transverse uncertainty along 113 km in the worst projection. Endpoint terms must be included when endpoints change. If relative proper clock rates must be advanced to the chosen coordinate epoch over 10,000 s, a .15 fs budget gives allowable geopotential-difference uncertainty of .001348 m²/s², about .137 mm of height in a fixed local g. A direct instantaneous convention need not incur this full extrapolation interval. Earth rotation/geopotential are examples; their uncertainties do not bound unmeasured optical asymmetries.

Illustrative standard uncertainties, in fs of epoch, at 10,000 s:

| Component | Standard uncertainty | Evidence required in a field application |
|---|---:|---|
| A and B optical reference planes | .20 each, correlation +.30 in a difference | Independent calibrations, common-standard covariance |
| Residual propagation nonreciprocity | .23 | Independent directional measurement or physical bound |
| Route/rotation correction | .12 | Survey and Earth-orientation uncertainty |
| Proper-time to coordinate-epoch advance | .15 | Clock-rate and geopotential metrology |
| Residual switching/dispersion after calibration | .16 | Measured switch closure and chromatic comparison |
| Random uncertainty of the fitted midpoint | .35 | Replicate runs or full measured covariance of slot means |

Assuming zero other cross-covariances gives residual systematic standard uncertainty .41400 fs and combined standard uncertainty .54213 fs. With an additional independently bounded Taylor remainder of .06 fs the illustrative 2u+.06 interval half-width is 1.14425 fs. A requirement of expanded uncertainty below 1 fs is therefore more restrictive. These are engineering allocations, not achieved measurements or measured confidence coverage. Bias/gauge uncertainty that has no supporting external evidence cannot be assigned a small value merely to close a budget.

## What the measured 113 km link establishes

Shen et al. compared optical timescales at Nanshan and Gaoyazi over a real 113 km free-space link. We replay the black aligned-link markers in the final paper's Figure 3a and independently convert its Figure 3c MDEV by TDEV(τ)=τ·MDEV(τ)/√3. The pixel scales are calibrated from the plotted axes, and a black circular ring template finds each marker centroid. Finite pixels and overlapping symbols limit precision; a two-pixel vertical error in panel a corresponds to approximately 4.3%. Values represent the authors' link estimate with its stated assumptions about the compared links. No raw trial series is reconstructed. [Final paper and Fig. 3](https://doi.org/10.1038/s41586-022-05228-5) · [Earlier preprint](https://arxiv.org/abs/2203.11272)

| Averaging time, approximately | TDEV from panel a | TDEV from panel c |
|---|---:|---:|
| 97 s | 0.726 fs | 0.717 fs |
| 964 s | 3.885 fs | 3.849 fs |
| 9.7 × 10³ s | 1.716 fs | 1.722 fs |
| 1.94 × 10⁴ s | 0.859 fs | 0.861 fs |

The publication also reports a fractional-frequency offset with uncertainty. A frequency offset constrains change of epoch and does not determine the epoch origin. In particular at the longer time the observed TDEV is below one femtosecond and remains compatible with an arbitrary constant epoch bias. No set of certified terminal-plane and common propagation offsets for an absolute sub-femtosecond result is supplied by these plots. The demonstrated result here is the calibration design, identifiability bound and reproducible analysis of measured stability. A field run with independently calibrated total absolute uncertainty remains open. [Problem background](https://arxiv.org/abs/2604.10243)
