# Step 7 verification: finite elements

| check | worst rel. error | tolerance | result | notes |
|---|---|---|---|---|
| annular membrane (hole): all modes below k = 12 | 8.43e-05 | 3e-04 | PASS | 22 modes; scipy Bessel cross-product roots |
| free square plate: finer mesh vs Ritz | 4.52e-04 | 2e-03 | PASS | 9 modes; Morley h = 1/100 |
| free square plate: Richardson vs Ritz | 1.03e-05 | 3e-04 | PASS | Ritz 196 terms (upper bound) |
| free square plate: Ritz vs Leissa (1969) | 2.03e-05 | 1e-03 | PASS | published to 4-5 digits |
| tapered spruce plate, grain 30 deg: finer mesh vs Ritz | 3.95e-03 | 1e-02 | PASS | 28 modes up to 900 Hz |
| tapered spruce plate, grain 30 deg: Richardson vs Ritz | 2.18e-03 | 3e-03 | PASS | Ritz 400 terms |
| tapered spruce plate: bracket (elements below, Ritz above), violations | 0.00e+00 | 0e+00 | PASS | lower and upper bounds |
| undercut bar (free-free): library vs independent beam elements | 1.25e-05 | 3e-05 | PASS | 10 modes up to 12 kHz; ratios 3.741, 8.106 |
