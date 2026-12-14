function cc = sdre_cf2x2_coeff(A, B, Q, R)
%SDRE_CF2X2_COEFF Coefficienti della forma chiusa 2x2 comuni alle 8 soluzioni P(i,j).
%   cc = sdre_cf2x2_coeff(A, B, Q, R)
%
%   Coefficienti c13...c25 come in closed_form2_K.m / blocchi Closed Form
%   P1-P2 del modello Closedform.slx (NON quelli dell'appendice del paper).
%   Valide per a22 = 0, b21 = 0, Q diagonale.
%
%   Accetta double (anche in generazione di codice) e sym/vpa (test analitico
%   in precisione arbitraria): le radici quadrate sono sempre nel campo complesso.

q11 = Q(1,1);
q22 = Q(2,2);
r11 = R(1,1);
a11 = A(1,1);
a21 = A(2,1);
a12 = A(1,2);
b11 = B(1,1);

c13 = 4 * a11 * a12 * r11 / (a21 * b11^2);
c14 = 2*(2*a11^2*a12^2*r11^2 - a11^2*b11^2*q22*r11 - 2*a12^3*a21*r11^2 - a12^2*b11^2*q11*r11 - 2*a12*a21*b11^2*q22*r11 - b11^4*q11*q22) / (a21^2 * b11^4);
c15 = 4*a11*a12*r11*(-a11^2*b11^2*q22*r11 - 2*a12^3*a21*r11^2 - a12^2*b11^2*q11*r11 - 2*a12*a21*b11^2*q22*r11 - b11^4*q11*q22) / (a21^3 * b11^6);
c16 = (a11^4*b11^2*q22^2*r11^2 + 4*a11^2*a12^3*a21*q22*r11^3 + 2*a11^2*a12^2*b11^2*q11*q22*r11^2 + 4*a11^2*a12*a21*b11^2*q22^2*r11^2 + 2*a11^2*b11^4*q11*q22^2*r11 + 4*a12^5*a21*q11*r11^3 - 4*a12^4*a21^2*q22*r11^3 + a12^4*b11^2*q11^2*r11^2 + 8*a12^3*a21*b11^2*q11*q22*r11^2 - 8*a12^2*a21^2*b11^2*q22^2*r11^2 + 2*a12^2*b11^4*q11^2*q22*r11 + 4*a12*a21*b11^4*q11*q22^2*r11 - 4*a21^2*b11^4*q22^3*r11 + b11^6*q11^2*q22^2) / (a21^4 * b11^6);
c3  = csqrt(r11) * csqrt(a12^2 * r11 + b11^2 * q22);

c17 = c14 - (3/8) * c13^2;
c18 = c15 - (1/2) * c13 * c14 + (1/8) * c13^3;
c19 = c16 - (1/4) * c13 * c15 + (1/16) * c13^2 * c14 - (3/256) * c13^4;
c24 = c17^3 + (27/2) * c18^2 - 36 * c19 * c17;
c20 = (c24 + csqrt(c24^2 - (c17^2 + 12 * c19)^3))^(1/3);

SR1 = sqrt(-(2 * c17)/3 + c20/3 + (c17^2 + 12 * c19)/(3 * c20));
c25 = 8 * c18 / (4 * SR1);
SR2 = sqrt(-(4 * c17)/3 - c20/3 - (c17^2 + 12 * c19)/(3 * c20) - c25);

cc.c3  = c3;
cc.c13 = c13;
cc.c17 = c17;
cc.c18 = c18;
cc.c19 = c19;
cc.SR1 = SR1;
cc.SR2 = SR2;
end

function y = csqrt(x)
% sqrt nel campo complesso: complex() per double (generazione di codice),
% sqrt diretta per sym/vpa (gia' complessa per argomenti negativi)
if isa(x, 'double') || isa(x, 'single')
    y = sqrt(complex(x));
else
    y = sqrt(x);
end
end
