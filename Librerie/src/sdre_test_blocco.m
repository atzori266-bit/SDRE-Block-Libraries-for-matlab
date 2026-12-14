function rep = sdre_test_blocco(blk, evento)
%SDRE_TEST_BLOCCO Esegue il test analitico dalla maschera del blocco SDRE Test Forma Chiusa.
%   rep = sdre_test_blocco(blk)            % pulsante "Esegui test analitico"
%   rep = sdre_test_blocco(blk, 'avvio')   % StartFcn: solo se l'opzione e' attiva
%
%   Legge dalla maschera A, B, Q, R (function handle delle variabili o
%   costanti), il dominio delle variabili e la soglia di validita' [%], li
%   valuta nel workspace base (o, se non risolti, nel model workspace) e
%   chiama sdre_test_matematico (richiede Symbolic Math Toolbox). Il
%   risultato e' salvato nel workspace base come 'sdre_test_risultato'.

if nargin >= 2 && strcmp(evento, 'avvio') && ~strcmp(get_param(blk, 'test_avvio'), 'on')
    rep = [];
    return
end

valuta  = @(nome) valuta_espr(blk, get_param(blk, nome));
Afun    = valuta('A_test');
Bfun    = valuta('B_test');
Qv      = valuta('Q_test');
Rv      = valuta('R_test');
dominio = valuta('dominio_test');
soglia  = valuta('soglia_test') / 100;

fprintf('\n[%s] test analitico prima della simulazione\n', getfullname(blk));
rep = sdre_test_matematico(Afun, Bfun, Qv, Rv, dominio, soglia, true);
assignin('base', 'sdre_test_risultato', rep);
fprintf(['Risultato salvato nel workspace base: sdre_test_risultato ' ...
         '(valide = 8 booleani, percentuale, insieme, condizioni)\n\n']);
end

function v = valuta_espr(blk, espr)
try
    v = evalin('base', espr);
catch errBase
    try
        hws = get_param(bdroot(blk), 'ModelWorkspace');
        v = hws.evalin(espr);
    catch
        rethrow(errBase);
    end
end
end
