# Step 6 verification: radiation, air loading, pipes

| check | worst rel. error | tolerance | result | notes |
|---|---|---|---|---|
| membrane mode radiation resistance | 2.56e-15 | 1e-06 | PASS | 6 modes, ka 0.8 to 3.7, vs far-field power |
| membrane mode radiation reactance | 5.85e-09 | 1e-05 | PASS | vs scipy quad with numerical transform |
| pipe input impedance L=0.6 a=0.0075 end=U | 4.20e-16 | 1e-09 | PASS | 5 Hz to 2 kHz, Z_in and end flow |
| pipe modes L=0.6 end=U: frequency | 1.97e-10 | 1e-06 | PASS | 11 peaks below 3000 Hz |
| pipe modes L=0.6 end=U: decay rate | 6.91e-07 | 2e-03 | PASS | half-power width |
| pipe modes L=0.6 end=U: modal mass | 4.15e-07 | 2e-03 | PASS | 1 / (2 alpha |Z_peak|) |
| pipe input impedance L=0.3 a=0.02 end=F | 3.19e-15 | 1e-09 | PASS | 5 Hz to 2 kHz, Z_in and end flow |
| pipe modes L=0.3 end=F: frequency | 6.63e-10 | 1e-06 | PASS | 5 peaks below 3000 Hz |
| pipe modes L=0.3 end=F: decay rate | 4.44e-07 | 2e-03 | PASS | half-power width |
| pipe modes L=0.3 end=F: modal mass | 3.15e-07 | 2e-03 | PASS | 1 / (2 alpha |Z_peak|) |
| pipe input impedance L=0.5 a=0.01 end=C | 4.67e-16 | 1e-09 | PASS | 5 Hz to 2 kHz, Z_in and end flow |
| pipe modes L=0.5 end=C: frequency | 8.44e-11 | 1e-06 | PASS | 8 peaks below 3000 Hz |
| pipe modes L=0.5 end=C: decay rate | 8.65e-07 | 2e-03 | PASS | half-power width |
| pipe modes L=0.5 end=C: modal mass | 5.22e-07 | 2e-03 | PASS | 1 / (2 alpha |Z_peak|) |
