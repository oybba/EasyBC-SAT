Minimize
P1 + 2 P2 + P3 + 2 P4 + xorP1 + xorP2 + xorP3 + xorP4 + xorP5 + xorP6 + xorP7 + xorP8
Subject To
A1 + A2 + A3 + A4 + A5 + A6 + A7 + A8 + A9 + A10 + A11 + A12 + A13 + A14 + A15 + A16 >= 1
 + 4 A1 + 4 A2 + 4 A3 + 4 A4 - 1 A17 - 1 A18 - 1 A19 - 1 A20 - 5 P1 - 10 P2 >= 0
 + 0 A1 + 0 A2 + 0 A3 - 4 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 + 0 A1 + 0 A2 - 4 A3 + 0 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 + 0 A1 - 4 A2 + 0 A3 + 0 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 - 4 A1 + 0 A2 + 0 A3 + 0 A4 + 1 A17 + 1 A18 + 1 A19 + 1 A20 + 1 P1 + 2 P2 >= 0
 + 0 A1 + 0 A2 + 0 A3 + 0 A4 - 1 A17 - 1 A18 - 1 A19 - 1 A20 - 1 P1 - 2 P2 >= -4
A5 + A17 + A21 - 2 d1 >= 0
d1 - A5 >= 0
d1 - A17 >= 0
d1 - A21 >= 0
A5 - xorP1 >= 0
A17 - xorP1 >= 0
- A21 - xorP1 >= -1
- A5 - A17 + A21 + xorP1 >= -1
A6 + A18 + A22 - 2 d2 >= 0
d2 - A6 >= 0
d2 - A18 >= 0
d2 - A22 >= 0
A6 - xorP2 >= 0
A18 - xorP2 >= 0
- A22 - xorP2 >= -1
- A6 - A18 + A22 + xorP2 >= -1
A7 + A19 + A23 - 2 d3 >= 0
d3 - A7 >= 0
d3 - A19 >= 0
d3 - A23 >= 0
A7 - xorP3 >= 0
A19 - xorP3 >= 0
- A23 - xorP3 >= -1
- A7 - A19 + A23 + xorP3 >= -1
A8 + A20 + A24 - 2 d4 >= 0
d4 - A8 >= 0
d4 - A20 >= 0
d4 - A24 >= 0
A8 - xorP4 >= 0
A20 - xorP4 >= 0
- A24 - xorP4 >= -1
- A8 - A20 + A24 + xorP4 >= -1
 + 4 A9 + 4 A10 + 4 A11 + 4 A12 - 1 A25 - 1 A26 - 1 A27 - 1 A28 - 5 P3 - 10 P4 >= 0
 + 0 A9 + 0 A10 + 0 A11 - 4 A12 + 1 A25 + 1 A26 + 1 A27 + 1 A28 + 1 P3 + 2 P4 >= 0
 + 0 A9 + 0 A10 - 4 A11 + 0 A12 + 1 A25 + 1 A26 + 1 A27 + 1 A28 + 1 P3 + 2 P4 >= 0
 + 0 A9 - 4 A10 + 0 A11 + 0 A12 + 1 A25 + 1 A26 + 1 A27 + 1 A28 + 1 P3 + 2 P4 >= 0
 - 4 A9 + 0 A10 + 0 A11 + 0 A12 + 1 A25 + 1 A26 + 1 A27 + 1 A28 + 1 P3 + 2 P4 >= 0
 + 0 A9 + 0 A10 + 0 A11 + 0 A12 - 1 A25 - 1 A26 - 1 A27 - 1 A28 - 1 P3 - 2 P4 >= -4
A13 + A25 + A29 - 2 d5 >= 0
d5 - A13 >= 0
d5 - A25 >= 0
d5 - A29 >= 0
A13 - xorP5 >= 0
A25 - xorP5 >= 0
- A29 - xorP5 >= -1
- A13 - A25 + A29 + xorP5 >= -1
A14 + A26 + A30 - 2 d6 >= 0
d6 - A14 >= 0
d6 - A26 >= 0
d6 - A30 >= 0
A14 - xorP6 >= 0
A26 - xorP6 >= 0
- A30 - xorP6 >= -1
- A14 - A26 + A30 + xorP6 >= -1
A15 + A27 + A31 - 2 d7 >= 0
d7 - A15 >= 0
d7 - A27 >= 0
d7 - A31 >= 0
A15 - xorP7 >= 0
A27 - xorP7 >= 0
- A31 - xorP7 >= -1
- A15 - A27 + A31 + xorP7 >= -1
A16 + A28 + A32 - 2 d8 >= 0
d8 - A16 >= 0
d8 - A28 >= 0
d8 - A32 >= 0
A16 - xorP8 >= 0
A28 - xorP8 >= 0
- A32 - xorP8 >= -1
- A16 - A28 + A32 + xorP8 >= -1
A21 + A22 + A23 + A24 + A9 + A10 + A11 + A12 + A29 + A30 + A31 + A32 + A1 + A2 + A3 + A4 <= 15
Binary
d1
d2
d3
d4
d5
d6
d7
d8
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
P1
P2
P3
P4
xorP1
xorP2
xorP3
xorP4
xorP5
xorP6
xorP7
xorP8
End