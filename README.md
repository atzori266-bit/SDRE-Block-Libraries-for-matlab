YOU NEED ATLEAST MATLAB VERSION R2025B


All the blocks should be translatable in C besides ICARE, if you encouter any issues on that hit me up.
eigen schur and icare methds are usabe for nxn systems, the higher you go the less i tested it.

Closed form is fixed only to 2x2 but its more efficent computationally by a lot and you should first test the assumptions on ur own system before using them

For every block there is a tic toc function that tracks the computational time of the whole block process


Reference papers:
A. D. Biase, S. Longhi and A. Bonci, "Closed-form SDRE control solution for second-order non-linear systems," 2025 IEEE 64th Conference on Decision and Control (CDC), Rio de Janeiro, Brazil, 2025, pp. 1735-1740, doi: 10.1109/CDC57313.2025.11312622. 

A. Laub, "A Schur method for solving algebraic Riccati equations," in IEEE Transactions on Automatic Control, vol. 24, no. 6, pp. 913-921, December 1979, doi: 10.1109/TAC.1979.1102178.

Zhaojun Bai, James W. Demmel,
On swapping diagonal blocks in real Schur form, Linear Algebra and its Applications, Volume 186,1993,Pages 75-95,ISSN 0024-3795,https://doi.org/10.1016/0024-3795(93)90286-W.

B. N. DATTA, “NUMERICAL SOLUTIONS AND CONDITIONING OF ALGEBRAIC RICCATI EQUATIONS,” in Numerical Methods for Linear Control Systems, Elsevier, 2004, pp. 519–599. doi: 10.1016/b978-012203590-6/50017-3.

