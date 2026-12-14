# Open-data checks (EPICS2025, BremsLib, U.S. Standard Atmosphere 1976) against SpekPy PENELOPE tables

Output of `cargo run --release -p spectrix-validation --bin open_checks -- "$OPEN" "$SPEKPY_DATA"`.

```
== incoherent integral / EPDL MT504
Z=  1 1.01001 1.00061 1.00078 1.00052 1.00052
Z=  8 1.00032 1.00202 1.00101 1.00068 1.00047
Z= 13 1.00033 1.00206 1.00184 1.00058 1.00063
Z= 29 1.00032 1.00297 1.00164 1.00157 1.00110
Z= 74 1.00027 1.00252 1.00228 1.00042 1.00135
== mu/rho EPDL2025 vs SpekPy pene_mu (max |rel| over 1..150 keV, 0.5 keV grid, skipping 0.3 keV around edges)
Z=  4 max +0.0647 at 1.25 keV, mean |rel| 0.0068; at 20/50/100 keV: -0.0033 -0.0048 -0.0019
Z=  6 max +0.0443 at 1.25 keV, mean |rel| 0.0062; at 20/50/100 keV: +0.0108 -0.0040 -0.0022
Z=  7 max +0.0357 at 1.25 keV, mean |rel| 0.0059; at 20/50/100 keV: +0.0162 -0.0022 -0.0020
Z=  8 max +0.0263 at 2.75 keV, mean |rel| 0.0057; at 20/50/100 keV: +0.0159 -0.0014 -0.0026
Z= 13 max +0.0972 at 1.25 keV, mean |rel| 0.0045; at 20/50/100 keV: +0.0122 +0.0050 -0.0014
Z= 18 max +0.0615 at 1.25 keV, mean |rel| 0.0041; at 20/50/100 keV: +0.0072 +0.0073 +0.0011
Z= 29 max +0.0408 at 1.75 keV, mean |rel| 0.0046; at 20/50/100 keV: +0.0021 +0.0056 +0.0044
Z= 42 max +0.0798 at 1.25 keV, mean |rel| 0.0080; at 20/50/100 keV: +0.0084 +0.0055 +0.0069
Z= 74 max +0.0899 at 1.25 keV, mean |rel| 0.0154; at 20/50/100 keV: +0.0213 +0.0149 +0.0131
== muen/rho water: computed from EPICS2025 vs SpekPy pene_muen_water
water mass fractions [(1, 0.11189416815356178), (8, 0.8881058318464382)]
    1.000 keV  pene   3.9700e3  epics   4.0631e3  rel +0.0235
    1.049 keV  pene   3.5100e3  epics   3.5894e3  rel +0.0226
    1.250 keV  pene   2.2000e3  epics   2.2507e3  rel +0.0230
    1.500 keV  pene   1.3400e3  epics   1.3713e3  rel +0.0234
    1.750 keV  pene   8.7400e2  epics   8.9477e2  rel +0.0238
    2.000 keV  pene   6.0100e2  epics   6.1483e2  rel +0.0230
    2.500 keV  pene   3.1800e2  epics   3.2522e2  rel +0.0227
    3.000 keV  pene   1.8700e2  epics   1.9154e2  rel +0.0243
    3.240 keV  pene   1.4900e2  epics   1.5283e2  rel +0.0257
    3.500 keV  pene   1.1900e2  epics   1.2177e2  rel +0.0233
    4.000 keV  pene   7.9900e1  epics   8.1868e1  rel +0.0246
    5.000 keV  pene   4.0900e1  epics   4.1848e1  rel +0.0232
    6.000 keV  pene   2.3500e1  epics   2.4039e1  rel +0.0229
    7.000 keV  pene   1.4600e1  epics   1.4979e1  rel +0.0259
    8.000 keV  pene   9.6700e0  epics   9.9052e0  rel +0.0243
    9.000 keV  pene   6.7000e0  epics   6.8702e0  rel +0.0254
   10.000 keV  pene   4.8200e0  epics   4.9423e0  rel +0.0254
   11.000 keV  pene   3.5700e0  epics   3.6631e0  rel +0.0261
   12.500 keV  pene   2.3900e0  epics   2.4462e0  rel +0.0235
   15.000 keV  pene   1.3400e0  epics   1.3734e0  rel +0.0250
   16.202 keV  pene   1.0500e0  epics   1.0752e0  rel +0.0240
   17.500 keV  pene  8.2100e-1  epics  8.4158e-1  rel +0.0251
   20.000 keV  pene  5.3700e-1  epics  5.5011e-1  rel +0.0244
   25.000 keV  pene  2.6600e-1  epics  2.7234e-1  rel +0.0238
   30.000 keV  pene  1.5200e-1  epics  1.5582e-1  rel +0.0251
   35.000 keV  pene  9.7400e-2  epics  9.9419e-2  rel +0.0207
   40.000 keV  pene  6.8200e-2  epics  6.9502e-2  rel +0.0191
   50.000 keV  pene  4.1600e-2  epics  4.2255e-2  rel +0.0157
   60.000 keV  pene  3.1600e-2  epics  3.1903e-2  rel +0.0096
   70.000 keV  pene  2.7400e-2  epics  2.7651e-2  rel +0.0092
   80.000 keV  pene  2.5800e-2  epics  2.5975e-2  rel +0.0068
   90.000 keV  pene  2.5300e-2  epics  2.5415e-2  rel +0.0045
  100.000 keV  pene  2.5400e-2  epics  2.5457e-2  rel +0.0022
  110.000 keV  pene  2.5700e-2  epics  2.5736e-2  rel +0.0014
  125.000 keV  pene  2.6400e-2  epics  2.6417e-2  rel +0.0006
  150.000 keV  pene  2.7600e-2  epics  2.7633e-2  rel +0.0012
  175.000 keV  pene  2.8700e-2  epics  2.8730e-2  rel +0.0010
  200.000 keV  pene  2.9600e-2  epics  2.9678e-2  rel +0.0026
  250.000 keV  pene  3.1000e-2  epics  3.1054e-2  rel +0.0017
  273.861 keV  pene  3.1500e-2  epics  3.1522e-2  rel +0.0007
  300.000 keV  pene  3.1900e-2  epics  3.1946e-2  rel +0.0014
  336.768 keV  pene  3.2300e-2  epics  3.2378e-2  rel +0.0024
  350.000 keV  pene  3.2400e-2  epics  3.2477e-2  rel +0.0024
  400.000 keV  pene  3.2800e-2  epics  3.2809e-2  rel +0.0003
  500.000 keV  pene  3.3000e-2  epics  3.3018e-2  rel +0.0005
  600.000 keV  pene  3.2800e-2  epics  3.2881e-2  rel +0.0025
  700.000 keV  pene  3.2500e-2  epics  3.2545e-2  rel +0.0014
  800.000 keV  pene  3.2000e-2  epics  3.2110e-2  rel +0.0035
  848.528 keV  pene  3.1800e-2  epics  3.1861e-2  rel +0.0019
  900.000 keV  pene  3.1500e-2  epics  3.1602e-2  rel +0.0032
 1000.000 keV  pene  3.1000e-2  epics  3.1079e-2  rel +0.0025
== U.S. Standard Atmosphere 1976 dry air (Table 3 volume fractions, Table 10 density)
density 0.001225 g/cm3, mass fractions ["Z1:0.000000", "Z2:0.000001", "Z6:0.000131", "Z7:0.755202", "Z8:0.231768", "Z10:0.000013", "Z18:0.012882", "Z36:0.000003", "Z54:0.000000"]
== muen/rho air: computed from EPICS2025 vs SpekPy pene_muen_air
    1.000 keV  pene   3.4848e3  epics   3.5975e3  rel +0.0324
    1.173 keV  pene   2.2699e3  epics   2.3427e3  rel +0.0321
    1.250 keV  pene   1.9065e3  epics   1.9680e3  rel +0.0322
    1.400 keV  pene   1.3954e3  epics   1.4392e3  rel +0.0314
    1.500 keV  pene   1.1518e3  epics   1.1883e3  rel +0.0317
    1.750 keV  pene   7.4646e2  epics   7.6992e2  rel +0.0314
    2.000 keV  pene   5.1027e2  epics   5.2610e2  rel +0.0310
    2.500 keV  pene   2.6762e2  epics   2.7591e2  rel +0.0310
    3.000 keV  pene   1.5663e2  epics   1.6144e2  rel +0.0307
    3.206 keV  pene   1.2856e2  epics   1.4578e2  rel +0.1339
    3.206 keV  pene   1.3928e2  epics   1.4578e2  rel +0.0466
    3.224 keV  pene   1.3916e2  epics   1.4352e2  rel +0.0314
    3.251 keV  pene   1.3672e2  epics   1.4017e2  rel +0.0252
    3.500 keV  pene   1.1023e2  epics   1.1312e2  rel +0.0263
    3.619 keV  pene   9.9945e1  epics   1.0260e2  rel +0.0266
    4.000 keV  pene   7.4385e1  epics   7.6326e1  rel +0.0261
    5.000 keV  pene   3.8320e1  epics   3.9303e1  rel +0.0256
    6.000 keV  pene   2.2132e1  epics   2.2706e1  rel +0.0260
    7.000 keV  pene   1.3861e1  epics   1.4218e1  rel +0.0258
    8.000 keV  pene   9.2105e0  epics   9.4484e0  rel +0.0258
    9.000 keV  pene   6.4088e0  epics   6.5727e0  rel +0.0256
   10.000 keV  pene   4.6252e0  epics   4.7438e0  rel +0.0256
   12.500 keV  pene   2.3059e0  epics   2.3647e0  rel +0.0255
   14.000 keV  pene   1.6172e0  epics   1.6585e0  rel +0.0256
   15.000 keV  pene   1.3023e0  epics   1.3348e0  rel +0.0249
   17.500 keV  pene  8.0146e-1  epics  8.2144e-1  rel +0.0249
   20.000 keV  pene  5.2657e-1  epics  5.3923e-1  rel +0.0241
   25.000 keV  pene  2.6205e-1  epics  2.6843e-1  rel +0.0243
   28.663 keV  pene  1.7245e-1  epics  1.7652e-1  rel +0.0236
   30.000 keV  pene  1.5047e-1  epics  1.5385e-1  rel +0.0225
   35.000 keV  pene  9.6238e-2  epics  9.8206e-2  rel +0.0205
   40.000 keV  pene  6.7183e-2  epics  6.8405e-2  rel +0.0182
   50.000 keV  pene  4.0370e-2  epics  4.1031e-2  rel +0.0164
   60.000 keV  pene  3.0078e-2  epics  3.0436e-2  rel +0.0119
   70.000 keV  pene  2.5713e-2  epics  2.5955e-2  rel +0.0094
   80.000 keV  pene  2.3909e-2  epics  2.4079e-2  rel +0.0071
   90.000 keV  pene  2.3238e-2  epics  2.3358e-2  rel +0.0051
  100.000 keV  pene  2.3160e-2  epics  2.3258e-2  rel +0.0042
  125.000 keV  pene  2.3851e-2  epics  2.3940e-2  rel +0.0037
  140.000 keV  pene  2.4506e-2  epics  2.4528e-2  rel +0.0009
  150.000 keV  pene  2.4957e-2  epics  2.4954e-2  rel -0.0001
  175.000 keV  pene  2.5869e-2  epics  2.5900e-2  rel +0.0012
  187.083 keV  pene  2.6265e-2  epics  2.6324e-2  rel +0.0023
  200.000 keV  pene  2.6683e-2  epics  2.6730e-2  rel +0.0018
  250.000 keV  pene  2.7924e-2  epics  2.7945e-2  rel +0.0008
  300.000 keV  pene  2.8690e-2  epics  2.8737e-2  rel +0.0017
  324.037 keV  pene  2.8996e-2  epics  2.9005e-2  rel +0.0003
  350.000 keV  pene  2.9191e-2  epics  2.9211e-2  rel +0.0007
  386.867 keV  pene  2.9401e-2  epics  2.9458e-2  rel +0.0019
  400.000 keV  pene  2.9426e-2  epics  2.9509e-2  rel +0.0028
  474.342 keV  pene  2.9651e-2  epics  2.9693e-2  rel +0.0014
  500.000 keV  pene  2.9648e-2  epics  2.9691e-2  rel +0.0015
  574.456 keV  pene  2.9611e-2  epics  2.9602e-2  rel -0.0003
  600.000 keV  pene  2.9523e-2  epics  2.9566e-2  rel +0.0015
  673.537 keV  pene  2.9301e-2  epics  2.9345e-2  rel +0.0015
  700.000 keV  pene  2.9214e-2  epics  2.9263e-2  rel +0.0017
  800.000 keV  pene  2.8811e-2  epics  2.8872e-2  rel +0.0021
  900.000 keV  pene  2.8313e-2  epics  2.8414e-2  rel +0.0036
 1000.000 keV  pene  2.7828e-2  epics  2.7944e-2  rel +0.0042
== W lines EADL2025
K edge 69.529 keV lines ["58.116:0.2899", "59.483:0.5033", "67.121:0.0541", "67.418:0.1046", "67.808:0.0012", "67.873:0.0015", "69.200:0.0123", "69.269:0.0239", "69.429:0.0003", "69.442:0.0004", "69.633:0.0028", "69.643:0.0057", "69.681:0.0000", "69.682:0.0000"]
L1 edge 12.103 keV lines ["0.504:0.0002", "1.871:0.0196", "9.509:0.3275", "9.806:0.4100", "10.196:0.0095", "10.261:0.0142", "11.588:0.0804", "11.657:0.1067", "11.817:0.0013", "11.830:0.0021", "12.021:0.0124", "12.031:0.0160", "12.069:0.0000", "12.070:0.0001"]
L2 edge 11.546 keV lines ["1.367:0.0000", "8.777:0.0230", "9.302:0.0007", "9.692:0.8136", "10.988:0.0055", "11.153:0.0002", "11.313:0.1514", "11.527:0.0004", "11.488:0.0010", "11.527:0.0000", "11.565:0.0041"]
L3 edge 10.209 keV lines ["7.410:0.0477", "7.638:0.0004", "7.935:0.0004", "8.325:0.0810", "8.390:0.7146", "9.621:0.0089", "9.717:0.0001", "9.786:0.0001", "9.946:0.0141", "9.959:0.1267", "10.160:0.0001", "10.163:0.0004", "10.121:0.0018", "10.150:0.0000", "10.160:0.0000", "10.198:0.0004", "10.199:0.0033"]
```
