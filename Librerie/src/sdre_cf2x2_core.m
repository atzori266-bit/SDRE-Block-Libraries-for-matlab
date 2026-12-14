function [P, cf] = sdre_cf2x2_core(A, B, Q, R, i, j, cc)
%SDRE_CF2X2_CORE Soluzione P(i,j) in forma chiusa per sistemi 2x2 (formula di Ferrari).
%   [P, cf] = sdre_cf2x2_core(A, B, Q, R, i, j)
%   [P, cf] = sdre_cf2x2_core(A, B, Q, R, i, j, cc)   % cc = sdre_cf2x2_coeff(A, B, Q, R)
%
%   Coefficienti c13...c25 (sdre_cf2x2_coeff) e formule come in
%   closed_form2_K.m / blocchi Closed Form P1-P2 del modello Closedform.slx
%   (NON quelli dell'appendice del paper). Valide per a22 = 0, b21 = 0, Q diagonale.
%
%   Numerazione del paper, Theorem 1, eq. (9) e (15):
%     i = 1: p21 = (a12*r11 + c3)/b11^2      i = 2: p21 = (a12*r11 - c3)/b11^2
%     j = 1: p22 = -c13/4 + SR1/2 + SR2/2    j = 2: p22 = -c13/4 + SR1/2 - SR2/2
%     j = 3: p22 = -c13/4 - SR1/2 + SR2/2    j = 4: p22 = -c13/4 - SR1/2 - SR2/2
%     p11 = -(a11*p21 + a21*p22)/(a12 - b11^2*p21/r11)
%   Le formule (15) sono usate anche quando c18 = 0 (al posto della (14)).
%   P1 = P(1,1) (canonica per il pendolo), P2 = P(1,2).
%
%   P e' restituita COMPLESSA (senza real()). cf contiene i coefficienti
%   usati dai requisiti in sdre_cf2x2_valida. Accetta anche sym/vpa.

if nargin < 7
    cc = sdre_cf2x2_coeff(A, B, Q, R);
end

r11 = R(1,1);
a11 = A(1,1);
a21 = A(2,1);
a12 = A(1,2);
b11 = B(1,1);

c3  = cc.c3;
c13 = cc.c13;
SR1 = cc.SR1;
SR2 = cc.SR2;

% p21: ramo i
if i == 2
    p21 = (a12*r11 - c3) / b11^2;
else
    p21 = (a12*r11 + c3) / b11^2;
end

% p22: radice j
switch j
    case 2
        p22 = -c13/4 + 0.5*SR1 - 0.5*SR2;
    case 3
        p22 = -c13/4 - 0.5*SR1 + 0.5*SR2;
    case 4
        p22 = -c13/4 - 0.5*SR1 - 0.5*SR2;
    otherwise
        p22 = -c13/4 + 0.5*SR1 + 0.5*SR2;
end

% p11 (NB: segno meno)
p11 = -(a11*p21 + a21*p22) / (a12 - (b11^2*p21/r11));

P = [p11 p21; p21 p22];

cf.c13 = c13;
cf.c17 = cc.c17;
cf.c18 = cc.c18;
cf.c19 = cc.c19;
cf.SR1 = SR1;
cf.SR2 = SR2;
cf.c3  = c3;
cf.p21 = p21;
cf.p22 = p22;
cf.i   = i;
cf.j   = j;
end
