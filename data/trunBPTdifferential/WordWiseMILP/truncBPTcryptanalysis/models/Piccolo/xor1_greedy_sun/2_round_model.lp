Minimize
P1 + 2 P2 + P3 + 2 P4 + P5 + 2 P6 + P7 + 2 P8 + xorP1 + xorP2 + xorP3 + xorP4 + xorP5 + xorP6 + xorP7 + xorP8 + xorP9 + xorP10 + xorP11 + xorP12 + xorP13 + xorP14 + xorP15 + xorP16
Subject To
A1 + A2 + A3 + A4 + A5 + A6 + A7 + A8 + A9 + A10 + A11 + A12 + A13 + A14 + A15 + A16 >= 1
 + 4 A1 + 4 A2 + 4 A3 + 4 A4 - 1 A17 - 1 A18 - 1 A19 - 1 A20 - 5 P1 - 10 P2 >= 0
 + 0 A1 + 0 A2 + 0 A3 - 4 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 + 0 A1 + 0 A2 - 4 A3 + 0 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 + 0 A1 - 4 A2 + 0 A3 + 0 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 - 4 A1 + 0 A2 + 0 A3 + 0 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 + 0 A1 + 0 A2 + 0 A3 + 0 A4 - 1 A17 - 1 A18 - 1 A19 - 1 A20 - 1 P1 - 2 P2 >= -4
 + 4 A9 + 4 A10 + 4 A11 + 4 A12 - 1 A21 - 1 A22 - 1 A23 - 1 A24 - 5 P3 - 10 P4 >= 0
 + 0 A9 + 0 A10 + 0 A11 - 4 A12 + 1 A21 + 1 A22 + 1 A23 + 1 A24 + 1 P3 + 2 P4 >= 0
 + 0 A9 + 0 A10 - 4 A11 + 0 A12 + 1 A21 + 1 A22 + 1 A23 + 1 A24 + 1 P3 + 2 P4 >= 0
 + 0 A9 - 4 A10 + 0 A11 + 0 A12 + 1 A21 + 1 A22 + 1 A23 + 1 A24 + 1 P3 + 2 P4 >= 0
 - 4 A9 + 0 A10 + 0 A11 + 0 A12 + 1 A21 + 1 A22 + 1 A23 + 1 A24 + 1 P3 + 2 P4 >= 0
 + 0 A9 + 0 A10 + 0 A11 + 0 A12 - 1 A21 - 1 A22 - 1 A23 - 1 A24 - 1 P3 - 2 P4 >= -4
A17 + A5 + A25 - 2 d1 >= 0
d1 - A17 >= 0
d1 - A5 >= 0
d1 - A25 >= 0
A17 - xorP1 >= 0
A5 - xorP1 >= 0
- A25 - xorP1 >= -1
- A17 - A5 + A25 + xorP1 >= -1
A18 + A6 + A26 - 2 d2 >= 0
d2 - A18 >= 0
d2 - A6 >= 0
d2 - A26 >= 0
A18 - xorP2 >= 0
A6 - xorP2 >= 0
- A26 - xorP2 >= -1
- A18 - A6 + A26 + xorP2 >= -1
A19 + A7 + A27 - 2 d3 >= 0
d3 - A19 >= 0
d3 - A7 >= 0
d3 - A27 >= 0
A19 - xorP3 >= 0
A7 - xorP3 >= 0
- A27 - xorP3 >= -1
- A19 - A7 + A27 + xorP3 >= -1
A20 + A8 + A28 - 2 d4 >= 0
d4 - A20 >= 0
d4 - A8 >= 0
d4 - A28 >= 0
A20 - xorP4 >= 0
A8 - xorP4 >= 0
- A28 - xorP4 >= -1
- A20 - A8 + A28 + xorP4 >= -1
A21 + A13 + A29 - 2 d5 >= 0
d5 - A21 >= 0
d5 - A13 >= 0
d5 - A29 >= 0
A21 - xorP5 >= 0
A13 - xorP5 >= 0
- A29 - xorP5 >= -1
- A21 - A13 + A29 + xorP5 >= -1
A22 + A14 + A30 - 2 d6 >= 0
d6 - A22 >= 0
d6 - A14 >= 0
d6 - A30 >= 0
A22 - xorP6 >= 0
A14 - xorP6 >= 0
- A30 - xorP6 >= -1
- A22 - A14 + A30 + xorP6 >= -1
A23 + A15 + A31 - 2 d7 >= 0
d7 - A23 >= 0
d7 - A15 >= 0
d7 - A31 >= 0
A23 - xorP7 >= 0
A15 - xorP7 >= 0
- A31 - xorP7 >= -1
- A23 - A15 + A31 + xorP7 >= -1
A24 + A16 + A32 - 2 d8 >= 0
d8 - A24 >= 0
d8 - A16 >= 0
d8 - A32 >= 0
A24 - xorP8 >= 0
A16 - xorP8 >= 0
- A32 - xorP8 >= -1
- A24 - A16 + A32 + xorP8 >= -1
 + 4 A25 + 4 A26 + 4 A31 + 4 A32 - 1 A33 - 1 A34 - 1 A35 - 1 A36 - 5 P5 - 10 P6 >= 0
 + 0 A25 + 0 A26 + 0 A31 - 4 A32 + 1 A33 + 1 A34 + 1 A35 + 1 A36 + 1 P5 + 2 P6 >= 0
 + 0 A25 + 0 A26 - 4 A31 + 0 A32 + 1 A33 + 1 A34 + 1 A35 + 1 A36 + 1 P5 + 2 P6 >= 0
 + 0 A25 - 4 A26 + 0 A31 + 0 A32 + 1 A33 + 1 A34 + 1 A35 + 1 A36 + 1 P5 + 2 P6 >= 0
 - 4 A25 + 0 A26 + 0 A31 + 0 A32 + 1 A33 + 1 A34 + 1 A35 + 1 A36 + 1 P5 + 2 P6 >= 0
 + 0 A25 + 0 A26 + 0 A31 + 0 A32 - 1 A33 - 1 A34 - 1 A35 - 1 A36 - 1 P5 - 2 P6 >= -4
 + 4 A29 + 4 A30 + 4 A27 + 4 A28 - 1 A37 - 1 A38 - 1 A39 - 1 A40 - 5 P7 - 10 P8 >= 0
 + 0 A29 + 0 A30 + 0 A27 - 4 A28 + 1 A37 + 1 A38 + 1 A39 + 1 A40 + 1 P7 + 2 P8 >= 0
 + 0 A29 + 0 A30 - 4 A27 + 0 A28 + 1 A37 + 1 A38 + 1 A39 + 1 A40 + 1 P7 + 2 P8 >= 0
 + 0 A29 - 4 A30 + 0 A27 + 0 A28 + 1 A37 + 1 A38 + 1 A39 + 1 A40 + 1 P7 + 2 P8 >= 0
 - 4 A29 + 0 A30 + 0 A27 + 0 A28 + 1 A37 + 1 A38 + 1 A39 + 1 A40 + 1 P7 + 2 P8 >= 0
 + 0 A29 + 0 A30 + 0 A27 + 0 A28 - 1 A37 - 1 A38 - 1 A39 - 1 A40 - 1 P7 - 2 P8 >= -4
A33 + A9 + A41 - 2 d9 >= 0
d9 - A33 >= 0
d9 - A9 >= 0
d9 - A41 >= 0
A33 - xorP9 >= 0
A9 - xorP9 >= 0
- A41 - xorP9 >= -1
- A33 - A9 + A41 + xorP9 >= -1
A34 + A10 + A42 - 2 d10 >= 0
d10 - A34 >= 0
d10 - A10 >= 0
d10 - A42 >= 0
A34 - xorP10 >= 0
A10 - xorP10 >= 0
- A42 - xorP10 >= -1
- A34 - A10 + A42 + xorP10 >= -1
A35 + A3 + A43 - 2 d11 >= 0
d11 - A35 >= 0
d11 - A3 >= 0
d11 - A43 >= 0
A35 - xorP11 >= 0
A3 - xorP11 >= 0
- A43 - xorP11 >= -1
- A35 - A3 + A43 + xorP11 >= -1
A36 + A4 + A44 - 2 d12 >= 0
d12 - A36 >= 0
d12 - A4 >= 0
d12 - A44 >= 0
A36 - xorP12 >= 0
A4 - xorP12 >= 0
- A44 - xorP12 >= -1
- A36 - A4 + A44 + xorP12 >= -1
A37 + A1 + A45 - 2 d13 >= 0
d13 - A37 >= 0
d13 - A1 >= 0
d13 - A45 >= 0
A37 - xorP13 >= 0
A1 - xorP13 >= 0
- A45 - xorP13 >= -1
- A37 - A1 + A45 + xorP13 >= -1
A38 + A2 + A46 - 2 d14 >= 0
d14 - A38 >= 0
d14 - A2 >= 0
d14 - A46 >= 0
A38 - xorP14 >= 0
A2 - xorP14 >= 0
- A46 - xorP14 >= -1
- A38 - A2 + A46 + xorP14 >= -1
A39 + A11 + A47 - 2 d15 >= 0
d15 - A39 >= 0
d15 - A11 >= 0
d15 - A47 >= 0
A39 - xorP15 >= 0
A11 - xorP15 >= 0
- A47 - xorP15 >= -1
- A39 - A11 + A47 + xorP15 >= -1
A40 + A12 + A48 - 2 d16 >= 0
d16 - A40 >= 0
d16 - A12 >= 0
d16 - A48 >= 0
A40 - xorP16 >= 0
A12 - xorP16 >= 0
- A48 - xorP16 >= -1
- A40 - A12 + A48 + xorP16 >= -1
P1 + 2 P2 + P3 + 2 P4 + P5 + 2 P6 + P7 + 2 P8 + xorP1 + xorP2 + xorP3 + xorP4 + xorP5 + xorP6 + xorP7 + xorP8 + xorP9 + xorP10 + xorP11 + xorP12 + xorP13 + xorP14 + xorP15 + xorP16 + A41 + A42 + A47 + A48 + A29 + A30 + A31 + A32 + A45 + A46 + A43 + A44 + A25 + A26 + A27 + A28 <= 15
A41 + A42 + A47 + A48 + A29 + A30 + A31 + A32 + A45 + A46 + A43 + A44 + A25 + A26 + A27 + A28 <= 15
Binary
d1
d2
d3
d4
d5
d6
d7
d8
d9
d10
d11
d12
d13
d14
d15
d16
A1
A2
A3
A4
A5
A6
A7
A8
A9
A10
A11
A12
A13
A14
A15
A16
A17
A18
A19
A20
A21
A22
A23
A24
A25
A26
A27
A28
A29
A30
A31
A32
A33
A34
A35
A36
A37
A38
A39
A40
A41
A42
A43
A44
A45
A46
A47
A48
P1
P2
P3
P4
P5
P6
P7
P8
xorP1
xorP2
xorP3
xorP4
xorP5
xorP6
xorP7
xorP8
xorP9
xorP10
xorP11
xorP12
xorP13
xorP14
xorP15
xorP16
End