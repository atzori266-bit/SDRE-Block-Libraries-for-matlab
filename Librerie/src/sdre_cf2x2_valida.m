function [stab, canon, d] = sdre_cf2x2_valida(A, B, Q, R, P, cf)
%SDRE_CF2X2_VALIDA Requisiti di una soluzione P(i,j) in forma chiusa 2x2, in un punto.
%   [stab, canon, d] = sdre_cf2x2_valida(A, B, Q, R, P, cf)
%
%   P, cf: uscite di sdre_cf2x2_core. Requisiti (campi di d), scritti come
%   nei file RegioniAmmissibiliNoPaper.m / mah.m e TESTRICCATI.m:
%
%   ass1 - Assumption 1 (paper): Q semidefinita positiva, R definita positiva
%   ass2 - b11 ~= 0
%   ass3 - a12*r11 ~= b11*(b11*p21 + b21*p22)
%   ass4 - a12^2*r11 + b11^2*q22 + 2*a22*b11^2*p22 - 2*a12*b11*b21*p22 ~= 0
%   ass5 - a21*b11^2 + (a22 - a11)*b11*b21 - a12*b21^2 ~= 0
%   ass6 - real(a12^2*r11 + b11^2*q22 - 2*b11*c11*p22) > 0,  c11 = a12*b21 - a22*b11
%   radici_reali - p22 reale (tol = 1e-6):
%       OPZIONE 1, abs(c18) < tol: delta = c17^2 - 4*c19 >= -tol e
%           c17 <= sqrt(max(0,delta)) + tol    per le radici 1,2 della (14)
%           c17 <= -sqrt(max(0,delta)) + tol   per le radici 3,4 della (14)
%           (la radice j della (15) e' associata alla radice piu' vicina della (14))
%       OPZIONE 2, altrimenti: abs(imag(+-SR1 +-SR2)) < tol con i segni di j
%   residuo - norm(A'*P + P*A - P*B*(B'/R)*P + Q)            (TESTRICCATI)
%   pd      - P(1,1) > 0 && det(P) > 0                       (TESTRICCATI)
%   hurwitz - all(real(eig(A - B*(B'/R)*P)) < 0)             (TESTRICCATI)
%
%   stab  = ass1..ass6 && radici_reali && hurwitz   (soluzione stabilizzante)
%   canon = stab && residuo < 1e-6 && pd            (soluzione canonica della CARE)

tol = 1e-6;

a11 = A(1,1); a12 = A(1,2); a21 = A(2,1); a22 = A(2,2);
b11 = B(1,1); b21 = B(2,1);
q22 = Q(2,2); r11 = R(1,1);
c11 = a12*b21 - a22*b11;
p21 = cf.p21;
p22 = cf.p22;

% ---- Assunzioni ----------------------------------------------------------
d.ass1 = all(eig((Q + Q')/2) >= 0) && all(eig((R + R')/2) > 0);
d.ass2 = (b11 ~= 0);
d.ass3 = (a12*r11 ~= b11*(b11*p21 + b21*p22));
d.ass4 = (a12^2*r11 + b11^2*q22 + 2*a22*b11^2*p22 - 2*a12*b11*b21*p22 ~= 0);
d.ass5 = (a21*b11^2 + (a22 - a11)*b11*b21 - a12*b21^2 ~= 0);
d.ass6 = (real(a12^2*r11 + b11^2*q22 - 2*b11*c11*p22) > 0);

% ---- Radici reali --------------------------------------------------------
c13 = cf.c13; c17 = cf.c17; c18 = cf.c18; c19 = cf.c19;
SR1 = cf.SR1; SR2 = cf.SR2;
if abs(c18) < tol
    % OPZIONE 1: c18 nullo
    delta = c17^2 - 4*c19;
    if delta >= -tol
        cond_p22_12 = c17 <= sqrt(max(0, delta)) + tol;
        cond_p22_34 = c17 <= -sqrt(max(0, delta)) + tol;
    else
        cond_p22_12 = false;
        cond_p22_34 = false;
    end
    % radici (14): 1,2 con -c17 + sqrt(delta), 3,4 con -c17 - sqrt(delta)
    sd = sqrt(complex(delta));
    r12 = sqrt((-c17 + sd)/2);
    r34 = sqrt((-c17 - sd)/2);
    y = p22 + c13/4;
    dist12 = min(abs(y - r12), abs(y + r12));
    dist34 = min(abs(y - r34), abs(y + r34));
    if dist12 <= dist34
        d.radici_reali = cond_p22_12;
    else
        d.radici_reali = cond_p22_34;
    end
else
    % OPZIONE 2: ramo originario
    s1 = 1; s2 = 1;
    if cf.j == 3 || cf.j == 4
        s1 = -1;
    end
    if cf.j == 2 || cf.j == 4
        s2 = -1;
    end
    d.radici_reali = abs(imag(s1*SR1 + s2*SR2)) < tol;
end

% ---- TESTRICCATI ---------------------------------------------------------
Pr = real(P);
d.residuo = Inf;
d.pd      = false;
d.hurwitz = false;
if all(isfinite(Pr(:)))
    CARE = A'*Pr + Pr*A - Pr*B*(B'/R)*Pr + Q;
    d.residuo = norm(CARE);
    d.pd      = Pr(1,1) > 0 && det(Pr) > 0;
    d.hurwitz = all(real(eig(A - B*(B'/R)*Pr)) < 0);
end

stab = d.ass1 && d.ass2 && d.ass3 && d.ass4 && d.ass5 && d.ass6 && ...
       d.radici_reali && d.hurwitz;
canon = stab && (d.residuo < 1e-6) && d.pd;
end
