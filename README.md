# PC-3992 · Calibrating the absolute epoch of two optical clocks

A four-state scheme with 24 equally spaced exposures separates all quadratic drifts that change under two independent reversals. This length is minimal for unweighted, equal-exposure cancellation. A finite-exposure estimator, external-calibration conditions and a covariance budget specify how to infer the clock offset at a stated midpoint. A common unreversed asymmetry requires external calibration. On published 113 km data, the measured time deviation is about 1.72 fs at 9.7 ks and 0.86 fs at 19.4 ks. The field demonstration of calibrated absolute epoch uncertainty below 1 fs remains open.

[Proof, evidence and budget](proof.md) · [Audit](audit.md) · [Work log](log.md) · [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3992)

## Reproduction

Run in this directory. The first script needs only Python 3, the second NumPy, and the third Pillow and the published Figure 3 PNG. Without an argument the final script fetches the publisher's file. You may instead pass its local path. It checks the input checksum before fitting the markers.

    python3 -I -B verify.py
    python3 -B independent.py
    python3 -B archive.py

[Exact results](check_output.txt) · [Independent results](independent_output.txt) · [Archival measurements](archive_output.txt) · [Shen et al.](https://doi.org/10.1038/s41586-022-05228-5)
