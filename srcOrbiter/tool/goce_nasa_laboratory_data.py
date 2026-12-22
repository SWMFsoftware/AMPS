"""Readbacks of the NASA TP-3701 scan, preserving the printed values.

The embedded PDF text has corrupted numeric glyphs. These rows were read
from rasterized table pages of the pinned NASA archive. The key is the
printed table number (PDF page = table + 16). No OCR fixes are inferred
from model outputs. Keep the published fit inputs distinct from the force
coefficients measured with the torsion balance.
"""

PDF_SHA256 = "ed621db572dda52e18906d1a64df2f3e2a5205ef464c24fd29989780bcdc7ffa"
ANGLES_DEG = (0, 25, 50, 75, 85)
MATERIALS = ("solar-array", "sio2-kapton", "kapton", "z93-al")
SPEEDS_M_S = (1870, 3180)

# Columns are f_t, f_n, mean speed ratio, mean speed [m/s] and angle [deg].
# The last three are calculated from the reduced force coefficients by NASA.
FORCE_ROWS = {
    5: """0 1.26 .262 491 0
           .362 1.17 .274 513 12.8
           .628 .949 .335 629 24.3
           .679 .581 .431 808 41.7
           .522 .340 .537 1010 61.9""",
    6: """0 1.25 .247 464 0
           .350 1.16 .267 501 15.8
           .602 .945 .344 645 28.5
           .658 .603 .462 865 41.9
           .578 .412 .530 993 52.1""",
    7: """0 1.25 .248 465 0
           .366 1.19 .288 540 11.3
           .638 .959 .341 639 22.1
           .740 .609 .417 781 32.8
           .722 .403 .418 784 40.9""",
    8: """0 1.21 .211 395 0
           .408 1.12 .218 409 3.82
           .747 .889 .247 463 4.45
           .962 .506 .247 464 .857
           .987 .308 .221 414 2.34""",
    21: """0 1.28 .282 896 0
            .400 1.19 .287 912 4.60
            .662 .942 .317 1010 19.1
            .653 .593 .458 1460 43.1
            .468 .371 .600 1910 61.8""",
    22: """0 1.27 .273 869 0
            .380 1.16 .258 820 9.52
            .633 .937 .323 1028 24.3
            .613 .597 .488 1554 46.2
            .509 .412 .585 1862 56.2""",
    23: """0 1.22 .219 698 0
            .379 1.12 .221 704 11.4
            .656 .918 .297 943 21.8
            .656 .559 .431 1370 45.9
            .555 .347 .512 1630 59.5""",
    24: """0 1.17 .170 539 0
            .429 1.06 .157 499 -2.20
            .798 .834 .194 617 -9.33
            1.00 .438 .183 583 -11.6
            1.01 .241 .155 492 -4.48""",
}

# Columns S, drift speed [m/s], signed drift angle [deg] and model T_s [K].
# S is redundant. NASA uses S=U/sqrt(2 k T_s/m). The 318 K entry in
# Table 53 (0 degrees) is retained as printed despite the S inconsistency.
FIT_ROWS = {
    37: """.669 266 0 267
            .774 306 21.7 264
            1.26 484 32.3 247
            1.94 711 49.0 226
            2.66 938 71.4 210""",
    38: """.531 214 0 273
            .718 286 28.4 268
            1.32 505 37.5 246
            2.18 781 47.7 216
            2.68 925 58.0 202""",
    39: """.540 217 0 273
            .896 351 17.5 259
            1.31 499 28.8 244
            1.86 682 38.4 225
            1.85 682 48.9 229""",
    40: """.153 63.4 0 289
            .237 97.7 16.2 286
            .529 213 9.71 274
            .532 214 1.86 273
            .265 109 8.92 284""",
    53: """2.06 802 0 318
            2.11 820 5.12 255
            2.38 926 20.8 255
            3.54 1400 45.3 264
            4.55 1860 64.6 283""",
    54: """1.98 771 0 255
            1.83 714 10.9 256
            2.43 947 26.5 256
            3.77 1500 48.4 267
            4.48 1820 58.5 277""",
    55: """1.44 565 0 260
            1.46 572 14.1 260
            2.19 854 24.8 256
            3.31 1310 48.8 264
            3.89 1570 63.1 276""",
    56: """.846 339 0 260
            .669 270 -4.05 260
            1.15 456 -12.7 256
            1.02 405 -16.8 264
            .64 259 -8.51 276""",
}

# Table 65, He f_t, H2 f_t, printed difference [%], followed by the same
# three normal columns. The H2 columns repeat Table 5. Keep the reported
# percentages even when they differ from computing ratios of printed values.
CARRIER_ROWS = """0 0 0 1.34 1.26 6.0
                  .379 .362 4.6 1.24 1.17 6.4
                  .648 .628 3.2 1.02 .949 7.7
                  .696 .679 2.6 .643 .581 10.7
                  .578 .522 10.7 .430 .340 26.6"""
