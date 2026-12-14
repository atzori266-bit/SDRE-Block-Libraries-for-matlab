function build_sdre_library(urlRepository)
%BUILD_SDRE_LIBRARY Genera SDRE_Lib.slx e i blocchi autonomi in blocchi/.
%   build_sdre_library                 % link al repository GitHub del progetto
%   build_sdre_library(urlRepository)  % altro link nella scheda Informazioni ('' = nessuno)
%
%   Ogni metodo diventa un blocco MATLAB Function mascherato il cui codice
%   e' copiato dai file di src/ (funzione principale + eventuali funzioni
%   di supporto accodate come funzioni locali). Il blocco SDRE Test Forma
%   Chiusa e' un sottosistema mascherato (Clock + MATLAB Function) con il
%   test analitico eseguito all'avvio della simulazione; il codice del test
%   e' incorporato nel blocco (UserData), quindi non serve src/ sul path.
%
%   Oltre alla libreria SDRE_Lib.slx (Library Browser), ogni blocco e'
%   salvato da solo in blocchi/<nome>.slx: un modello che contiene solo il
%   blocco, da aprire e copiare nel proprio modello. Tutti i blocchi sono
%   autonomi: non dipendono da altri file.
%
%   Modificare i sorgenti e rilanciare questo script per aggiornare tutto.

if nargin < 1
    urlRepository = 'https://github.com/atzori266-bit/SDRE-Block-Libraries-for-matlab';
end

root = fileparts(mfilename('fullpath'));
lib  = 'SDRE_Lib';
libFile = fullfile(root, [lib '.slx']);
dirBlocchi = fullfile(root, 'blocchi');

if bdIsLoaded(lib)
    close_system(lib, 0);
end
if exist(libFile, 'file')
    delete(libFile);
end

new_system(lib, 'Library');
set_param(lib, 'EnableLBRepository', 'on');   % visibile nel Library Browser

popupSegno = {'u = K*x   (K = -inv(R)*B''*P)', 'u = -K*x  (K = inv(R)*B''*P)'};
parSegno = popup('segno', 'Convenzione del guadagno', popupSegno);

popupRiordino = {'Bai-Demmel (compatibile codegen)', 'ordschur (solo simulazione)'};
parRiordino = popup('riordino', 'Riordino della forma di Schur', popupRiordino);

dimGen = struct('A', -1, 'B', -1, 'Q', -1, 'R', -1);              % ereditate
dim2x2 = struct('A', [2 2], 'B', [2 1], 'Q', [2 2], 'R', [1 1]);   % fisse

inGen = {
    '1- A(x): matrice SDC (state-dependent coefficient), n x n, con A(x)*x = f(x)'
    '2- B(x): matrice degli ingressi, n x m'
    '3- Q(x): peso dello stato nel costo, n x n, simmetrica semidefinita positiva'
    '4- R(x): peso dell''ingresso nel costo, m x m, simmetrica definita positiva'
    'Le dimensioni n e m sono ereditate dai segnali collegati: non vanno impostate.'};
in2x2 = {
    '1- A(x): 2 x 2 con a22 = 0 e a21 ~= 0'
    '2- B(x): 2 x 1 con b21 = 0 e b11 ~= 0'
    '3- Q(x): 2 x 2 diagonale, semidefinita positiva'
    '4- R(x): 1 x 1, positivo'
    'Dimensioni FISSE: la forma chiusa vale solo per sistemi 2 x 2.'};
outMetodo = {
    '1- K(x): guadagno SDRE, m x n (u = K*x oppure u = -K*x secondo la convenzione scelta)'
    '2- t_calc: tempo di calcolo del passo [s]'};

hlpCF = [ ...
    'PRIMA DELL''USO verificare con il blocco SDRE Test Forma Chiusa che la soluzione ' ...
    'sia stabilizzante sull''insieme di lavoro, poi sostituire il blocco Test con questo ' ...
    'sugli stessi ingressi.'];

b = {};
b{end+1} = struct( ...
    'Name', 'SDRE Autovalori', 'File', 'SDRE_Autovalori', 'Src', {{'sdre_eigen'}}, ...
    'Title', 'SDRE - metodo degli autovettori', ...
    'Desc', ['Calcola P dagli n autovettori stabili dell''Hamiltoniana ' ...
             'H = [A, -B*inv(R)*B''; -Q, -A''] (P = X2/X1) e K = -inv(R)*B''*P.'], ...
    'Icon', 'SDRE\nAutovalori\nn x n', 'Dims', dimGen, 'In', {inGen}, ...
    'Out', {{'K', 't_calc'}}, 'OutTxt', {outMetodo}, 'Params', {{parSegno}});
b{end+1} = struct( ...
    'Name', 'SDRE Schur', 'File', 'SDRE_Schur', 'Src', {{'sdre_schur'}}, ...
    'Title', 'SDRE - metodo di Schur (Laub)', ...
    'Desc', ['Forma di Schur reale ordinata dell''Hamiltoniana, P = U21/U11. ' ...
             'Il riordino Bai-Demmel e'' scritto a mano ed e'' compatibile con ' ...
             'la generazione di codice; ordschur usa MATLAB (extrinsic).'], ...
    'Icon', 'SDRE\nSchur (Laub)\nn x n', 'Dims', dimGen, 'In', {inGen}, ...
    'Out', {{'K', 't_calc'}}, 'OutTxt', {outMetodo}, 'Params', {{parSegno, parRiordino}});
b{end+1} = struct( ...
    'Name', 'SDRE ICARE', 'File', 'SDRE_ICARE', 'Src', {{'sdre_icare'}}, ...
    'Title', 'SDRE - icare', ...
    'Desc', ['Risolve la CARE con icare (Control System Toolbox), chiamata ' ...
             'extrinsic: solo simulazione, niente generazione di codice.'], ...
    'Icon', 'SDRE\nICARE\nn x n', 'Dims', dimGen, 'In', {inGen}, ...
    'Out', {{'K', 't_calc'}}, 'OutTxt', {outMetodo}, 'Params', {{parSegno}});
b{end+1} = struct( ...
    'Name', 'SDRE Closed Form P1', 'File', 'SDRE_ClosedForm_P1', ...
    'Src', {{'sdre_closedform2x2_p1', 'sdre_cf2x2_core', 'sdre_cf2x2_coeff'}}, ...
    'Title', 'SDRE - forma chiusa 2x2, soluzione P1 = P(1,1)', ...
    'Desc', ['Soluzione analitica (Ferrari) della SDRE per sistemi 2x2, P(1,1) nella ' ...
             'numerazione del paper (soluzione canonica): p21 = (a12*r11 + c3)/b11^2, ' ...
             'p22 = -c13/4 + SR1/2 + SR2/2. ' hlpCF], ...
    'Icon', 'SDRE\nClosed Form P1\nP(1,1)  2 x 2', 'Dims', dim2x2, 'In', {in2x2}, ...
    'Out', {{'K', 't_calc'}}, 'OutTxt', {outMetodo}, 'Params', {{parSegno}});
b{end+1} = struct( ...
    'Name', 'SDRE Closed Form P2', 'File', 'SDRE_ClosedForm_P2', ...
    'Src', {{'sdre_closedform2x2_p2', 'sdre_cf2x2_core', 'sdre_cf2x2_coeff'}}, ...
    'Title', 'SDRE - forma chiusa 2x2, soluzione P2 = P(1,2)', ...
    'Desc', ['Soluzione analitica (Ferrari) della SDRE per sistemi 2x2, P(1,2) nella ' ...
             'numerazione del paper (soluzione spuria ma stabilizzante): ' ...
             'p21 = (a12*r11 + c3)/b11^2, p22 = -c13/4 + SR1/2 - SR2/2. ' hlpCF], ...
    'Icon', 'SDRE\nClosed Form P2\nP(1,2)  2 x 2', 'Dims', dim2x2, 'In', {in2x2}, ...
    'Out', {{'K', 't_calc'}}, 'OutTxt', {outMetodo}, 'Params', {{parSegno}});

info = struct('url', urlRepository);

for k = 1:numel(b)
    x0 = 40 + (k-1)*200;
    srcFiles = percorsi(root, b{k}.Src);
    crea_blocco(lib, b{k}, srcFiles, [x0 40 x0+150 170], info);
end

dTest = crea_test(lib, root, parSegno, [40 240 230 390], info, in2x2);

save_system(lib, libFile);
fprintf('Libreria generata: %s\n', libFile);

% Un modello autonomo per blocco (come SDRE_controller.slx): si apre e si
% copia il blocco nel proprio modello, senza installare nulla
if ~exist(dirBlocchi, 'dir')
    mkdir(dirBlocchi);
end
delete(fullfile(dirBlocchi, '*.slx'));
tutti = [b, {dTest}];
for k = 1:numel(tutti)
    salva_autonomo(lib, tutti{k}, dirBlocchi);
end
close_system(lib, 0);
fprintf('Blocchi autonomi generati in: %s\n', dirBlocchi);
end

% -------------------------------------------------------------------------
function p = popup(nome, prompt, opzioni)
p = struct('Type', 'popup', 'Name', nome, 'Prompt', prompt, ...
    'Options', {opzioni}, 'Value', opzioni{1});
end

function p = edit(nome, prompt, valore)
p = struct('Type', 'edit', 'Name', nome, 'Prompt', prompt, ...
    'Options', {{}}, 'Value', valore);
end

function f = percorsi(root, src)
f = cellfun(@(s) fullfile(root, 'src', [s '.m']), src, 'UniformOutput', false);
end

function testo = unisci_sorgenti(srcFiles)
% Codice del blocco = funzione principale + funzioni di supporto (locali)
testo = '';
for i = 1:numel(srcFiles)
    if i > 1
        testo = [testo newline newline ...
            '% =========================================================================' newline]; %#ok<AGROW>
    end
    testo = [testo fileread(srcFiles{i})]; %#ok<AGROW>
end
end

function ch = scrivi_mfunction(blk, srcFiles)
ch = find(sfroot, '-isa', 'Stateflow.EMChart', 'Path', blk);
ch.Script = unisci_sorgenti(srcFiles);
end

function imposta_dato(ch, nome, dim)
dat = ch.find('-isa', 'Stateflow.Data', 'Name', nome);
if isequal(dim, -1)
    dat.Props.Array.Size = '-1';
else
    dat.Props.Array.Size = mat2str(dim);
end
end

function imposta_parametro(ch, nome)
dat = ch.find('-isa', 'Stateflow.Data', 'Name', nome);
dat.Scope   = 'Parameter';
dat.Tunable = false;
end

function disp_cmd = icona(testoIcona, nomiOut)
disp_cmd = sprintf('fprintf(''%s'');\n', testoIcona);
nomiPorteIn = {'A(x)', 'B(x)', 'Q(x)', 'R(x)'};
for i = 1:4
    disp_cmd = [disp_cmd sprintf('port_label(''input'', %d, ''%s'');\n', i, nomiPorteIn{i})]; %#ok<AGROW>
end
for i = 1:numel(nomiOut)
    etichetta = nomiOut{i};
    if strcmp(etichetta, 'K')
        etichetta = 'K(x)';
    end
    disp_cmd = [disp_cmd sprintf('port_label(''output'', %d, ''%s'');\n', i, etichetta)]; %#ok<AGROW>
end
end

function s = html(t)
s = strrep(strrep(strrep(t, '&', '&amp;'), '<', '&lt;'), '>', '&gt;');
end

function h = testo_aiuto(d, info)
% Aiuto del blocco in HTML, contenuto nella maschera (non dipende da file esterni)
li = @(c) strjoin(cellfun(@(s) ['<li>' html(s) '</li>'], c(:)', 'UniformOutput', false), '');
h = ['<h2>' html(d.Title) '</h2>' ...
     '<h3>Introduzione</h3><p>' html(intro_sdre()) '</p>' ...
     '<h3>Metodo</h3><p>' html(d.Desc) '</p>' ...
     '<h3>Ingressi</h3><ul>' li(d.In) '</ul>' ...
     '<h3>Uscite</h3><ul>' li(d.OutTxt) '</ul>' ...
     '<h3>Informazioni</h3><p>' html(testo_info()) '</p>'];
if ~isempty(info.url)
    h = [h '<p><a href="' info.url '">' html(info.url) '</a></p>'];
end
end

function t = intro_sdre()
t = ['La tecnica SDRE (State-Dependent Riccati Equation) e'' un controllo subottimo ' ...
     'per sistemi dx/dt = f(x) + B(x)*u scritti nella forma dx/dt = A(x)*x + B(x)*u, ' ...
     'con A(x) matrice SDC tale che A(x)*x = f(x). Il costo e'' ' ...
     'J = integrale di x''*Q(x)*x + u''*R(x)*u. Ad ogni passo il blocco risolve ' ...
     'l''equazione di Riccati A''*P + P*A - P*B*inv(R)*B''*P + Q = 0 con le matrici ' ...
     'valutate nello stato corrente e restituisce il guadagno K(x) della legge u = K(x)*x.'];
end

function t = testo_info()
t = ['SDRE Library: blocchi Simulink per il calcolo del guadagno SDRE. ' ...
     'Forma chiusa 2x2: A. Di Biase, S. Longhi, A. Bonci, "Closed-form SDRE control ' ...
     'solution for second-order non-linear systems", con i coefficienti c13-c25 ' ...
     'della libreria. Blocco autonomo: il codice e'' contenuto nel blocco, non servono ' ...
     'altri file sul path.'];
end

function maschera_schede(mk, d, info, tabExtra)
% Struttura della maschera come in SDRE_controller: descrizione in alto e
% schede Parametri / [tabExtra] / Aiuto / Informazioni
if nargin < 4
    tabExtra = {};
end
mk.Type        = d.Title;
mk.Description = d.Desc;
mk.Help        = testo_aiuto(d, info);
gr = mk.addDialogControl('Type', 'group', 'Name', 'GruppoDescrizione', 'Prompt', d.Title);
gr.addDialogControl('Type', 'text', 'Name', 'TestoDescrizione', 'Prompt', d.Desc);

tabs = mk.addDialogControl('Type', 'tabcontainer', 'Name', 'Schede');
tabs.addDialogControl('Type', 'tab', 'Name', 'TabParametri', 'Prompt', 'Parametri');
for i = 1:2:numel(tabExtra)
    tabs.addDialogControl('Type', 'tab', 'Name', tabExtra{i}, 'Prompt', tabExtra{i+1});
end
tAiuto =tabs.addDialogControl('Type', 'tab', 'Name', 'TabAiuto', 'Prompt', 'Aiuto');
tInfo  = tabs.addDialogControl('Type', 'tab', 'Name', 'TabInfo', 'Prompt', 'Informazioni');

g = tAiuto.addDialogControl('Type', 'group', 'Name', 'GruppoIntro', 'Prompt', 'Introduzione');
g.addDialogControl('Type', 'text', 'Name', 'TestoIntro', 'Prompt', intro_sdre());
g = tAiuto.addDialogControl('Type', 'group', 'Name', 'GruppoIngressi', 'Prompt', 'Ingressi');
for i = 1:numel(d.In)
    g.addDialogControl('Type', 'text', 'Name', sprintf('TestoIn%d', i), 'Prompt', d.In{i});
end
g = tAiuto.addDialogControl('Type', 'group', 'Name', 'GruppoUscite', 'Prompt', 'Uscite');
for i = 1:numel(d.OutTxt)
    g.addDialogControl('Type', 'text', 'Name', sprintf('TestoOut%d', i), 'Prompt', d.OutTxt{i});
end

g = tInfo.addDialogControl('Type', 'group', 'Name', 'GruppoInfo', 'Prompt', 'SDRE Library');
g.addDialogControl('Type', 'text', 'Name', 'TestoInfo', 'Prompt', testo_info());
if ~isempty(info.url)
    g.addDialogControl('Type', 'text', 'Name', 'TestoLink', 'Prompt', ...
        'Versione aggiornata, sorgenti e documentazione:');
    g.addDialogControl('Type', 'hyperlink', 'Name', 'LinkRepository', ...
        'Prompt', info.url, 'Callback', ['web(''' info.url ''', ''-browser'')']);
end
end

function crea_blocco(lib, d, srcFiles, pos, info)
blk = [lib '/' d.Name];
add_block('simulink/User-Defined Functions/MATLAB Function', blk, 'Position', pos);
ch = scrivi_mfunction(blk, srcFiles);

% Porte: dimensioni ingressi, uscite scalari, parametri non tunabili
nomiIn = fieldnames(d.Dims);
for i = 1:numel(nomiIn)
    imposta_dato(ch, nomiIn{i}, d.Dims.(nomiIn{i}));
end
for i = 2:numel(d.Out)
    imposta_dato(ch, d.Out{i}, 1);
end
for i = 1:numel(d.Params)
    imposta_parametro(ch, d.Params{i}.Name);
end

% Maschera
mk = Simulink.Mask.create(blk);
maschera_schede(mk, d, info);
mk.Display     = icona(d.Icon, d.Out);
mk.IconOpaque  = 'opaque';
for i = 1:numel(d.Params)
    aggiungi_parametro(mk, d.Params{i}, 'on', 'TabParametri');
end
end

function d = crea_test(lib, root, parSegno, pos, info, in2x2)
nome = 'SDRE Test Forma Chiusa';
blk = [lib '/' nome];
add_block('built-in/Subsystem', blk, 'Position', pos);

nomiIn  = {'A', 'B', 'Q', 'R'};
nomiOut = {'K', 'valide_sim', 'canonica'};
for i = 1:4
    add_block('built-in/Inport', [blk '/' nomiIn{i}], 'Port', num2str(i), ...
        'Position', [40 40+60*(i-1) 70 54+60*(i-1)]);
end
add_block('simulink/Sources/Clock', [blk '/Clock'], 'Position', [30 280 60 300]);
fn = [blk '/Test 8 soluzioni'];
add_block('simulink/User-Defined Functions/MATLAB Function', fn, 'Position', [180 60 360 280]);
ch = scrivi_mfunction(fn, percorsi(root, ...
    {'sdre_test_cf2x2', 'sdre_cf2x2_tutte', 'sdre_cf2x2_core', 'sdre_cf2x2_coeff', 'sdre_cf2x2_valida'}));
imposta_dato(ch, 'A', [2 2]);
imposta_dato(ch, 'B', [2 1]);
imposta_dato(ch, 'Q', [2 2]);
imposta_dato(ch, 'R', [1 1]);
imposta_dato(ch, 't', [1 1]);
imposta_dato(ch, 'valide_sim', [8 1]);
imposta_dato(ch, 'canonica', 1);
imposta_parametro(ch, 'segno');

for i = 1:3
    add_block('built-in/Outport', [blk '/' nomiOut{i}], 'Port', num2str(i), ...
        'Position', [440 80+70*(i-1) 470 94+70*(i-1)]);
end
for i = 1:4
    add_line(blk, [nomiIn{i} '/1'], sprintf('Test 8 soluzioni/%d', i), 'autorouting', 'on');
end
add_line(blk, 'Clock/1', 'Test 8 soluzioni/5', 'autorouting', 'on');
for i = 1:3
    add_line(blk, sprintf('Test 8 soluzioni/%d', i), [nomiOut{i} '/1'], 'autorouting', 'on');
end

% Codice del test analitico incorporato nel blocco: alla chiamata viene
% scritto in una cartella temporanea e aggiunto al path, cosi' il blocco
% funziona anche copiato da solo in un altro modello
nomiSrc = {'sdre_test_blocco', 'sdre_test_matematico', 'sdre_cf2x2_coeff', ...
           'sdre_cf2x2_core', 'sdre_cf2x2_valida'};
ud = struct('nomi', {strcat(nomiSrc, '.m')}, ...
            'testi', {cellfun(@fileread, percorsi(root, nomiSrc), 'UniformOutput', false)});
set_param(blk, 'UserDataPersistent', 'on', 'UserData', ud);
estrai = [ ...
    'sdre_tmp_u = get_param(gcb, ''UserData''); ' ...
    'sdre_tmp_d = fullfile(tempdir, ''SDRE_Lib_test''); ' ...
    'if ~exist(sdre_tmp_d, ''dir''), mkdir(sdre_tmp_d); end; ' ...
    'for sdre_tmp_k = 1:numel(sdre_tmp_u.nomi), ' ...
    'sdre_tmp_f = fopen(fullfile(sdre_tmp_d, sdre_tmp_u.nomi{sdre_tmp_k}), ''w'', ''n'', ''UTF-8''); ' ...
    'fprintf(sdre_tmp_f, ''%s'', sdre_tmp_u.testi{sdre_tmp_k}); fclose(sdre_tmp_f); end; ' ...
    'addpath(sdre_tmp_d); rehash path; ' ...
    'clear sdre_tmp_u sdre_tmp_d sdre_tmp_k sdre_tmp_f; '];
set_param(blk, 'StartFcn', [estrai 'sdre_test_blocco(gcb, ''avvio'');']);

% Maschera
desc = [ ...
    'Da usare prima di scegliere la soluzione in forma chiusa: si collega agli stessi ' ...
    'ingressi A, B, Q, R e restituisce quali delle 8 soluzioni P(i,j) (numerazione del ' ...
    'paper, s = 4*(i-1) + j) sono stabilizzanti secondo le assunzioni. Due risultati: ' ...
    '(1) TEST ANALITICO (Symbolic Math Toolbox), eseguito all''avvio della simulazione ' ...
    '(o con il pulsante) sul dominio delle variabili della scheda Test analitico, ' ...
    'indipendente dalla simulazione: condizioni analitiche semplificate, per ogni ' ...
    'soluzione insieme di validita'' esatto (es. [0, pi/2) U (pi/2, pi]), percentuale ' ...
    'del dominio (punti isolati esclusi) e booleano valida (percentuale >= soglia), ' ...
    'risultato in sdre_test_risultato; (2) TEST IN SIMULAZIONE: valide_sim (8 x 1) vale ' ...
    '1 per le soluzioni stabilizzanti in tutti i passi della simulazione. Il blocco fa ' ...
    'proseguire la simulazione con il K della soluzione canonica (uscita canonica = suo ' ...
    'indice); se non esiste, K = 0 con un warning. ATTENZIONE: il test e'' piu'' lento ' ...
    'dei blocchi soluzione. Finito il test, sostituire questo blocco con quello della ' ...
    'soluzione scelta.'];
d = struct('Name', nome, 'File', 'SDRE_Test_FormaChiusa', ...
    'Title', 'SDRE - test delle 8 soluzioni in forma chiusa 2x2', 'Desc', desc, ...
    'In', {in2x2}, 'OutTxt', {{ ...
        '1- K(x): guadagno della soluzione canonica, 1 x 2 (0 con un warning se non esiste)'
        '2- valide_sim: 8 x 1, 1 per le soluzioni P(i,j) stabilizzanti in tutti i passi della simulazione'
        '3- canonica: indice s = 4*(i-1) + j della soluzione canonica (0 se non esiste)'
        'Test analitico: risultato nel workspace base, variabile sdre_test_risultato'}});

mk = Simulink.Mask.create(blk);
maschera_schede(mk, d, info, {'TabTest', 'Test analitico'});
mk.Display = icona('SDRE\nTest forma chiusa\n8 soluzioni  2 x 2', nomiOut);
mk.IconOpaque = 'opaque';
tTest = mk.getDialogControl('TabTest');

aggiungi_parametro(mk, parSegno, 'on', 'TabParametri');

parTest = {
    edit('A_test', 'A(variabili) [function handle]', '@(th) [-0.26043, 23.98899*sin(th)/th; 1, 0]')
    edit('B_test', 'B(variabili) [function handle]', '@(th) [2.44623*cos(th); 0]')
    edit('Q_test', 'Q [matrice o function handle]', 'diag([10 100])')
    edit('R_test', 'R [scalare o function handle]', '1.222')
    edit('dominio_test', 'Dominio {[min, max] variabile 1, [min, max] variabile 2, ...}', '{[0, pi]}')
    edit('soglia_test', 'Soglia di validita'' [% del dominio]', '95')
    };
for i = 1:numel(parTest)
    aggiungi_parametro(mk, parTest{i}, 'off', 'TabTest');
end
mk.addParameter('Type', 'checkbox', 'Name', 'test_avvio', ...
    'Prompt', 'Esegui il test analitico all''avvio della simulazione', ...
    'Value', 'on', 'Evaluate', 'off', 'Tunable', 'off', 'Container', 'TabTest');
tTest.addDialogControl('Type', 'text', 'Name', 'TestoTest', 'Prompt', ...
    ['Richiede Symbolic Math Toolbox. A e B sono function handle delle variabili che ' ...
     'cambiano (es. @(th) oppure @(th, w)); il dominio ha un intervallo [min, max] per ogni ' ...
     'variabile, nello stesso ordine. Il test scrive le condizioni in forma analitica ' ...
     '(espressioni semplificate) e, con una variabile, trova i punti in cui cambiano in ' ...
     'forma esatta (es. th = pi/2) o, se non e'' possibile, a 50 cifre: restituisce ' ...
     'l''insieme di validita'' esatto di ogni soluzione e la percentuale del dominio. Con ' ...
     'piu'' variabili valuta una griglia (11 punti per intervallo, o il vettore dato) a 50 ' ...
     'cifre. Una soluzione e'' VALIDA se e'' stabilizzante in almeno la soglia indicata del ' ...
     'dominio. I punti isolati (insiemi di misura nulla) NON influiscono sulla ' ...
     'percentuale: sono segnalati a parte con un warning. Il calcolo simbolico e'' piu'' ' ...
     'lento di un test numerico (decine di secondi).']);
tTest.addDialogControl('Type', 'pushbutton', 'Name', 'EseguiTest', ...
    'Prompt', 'Esegui test analitico ora', ...
    'Callback', [estrai 'sdre_test_blocco(gcb);']);
end

function salva_autonomo(lib, d, dirBlocchi)
% Modello con il solo blocco (link alla libreria rimosso)
mdl = d.File;
if bdIsLoaded(mdl)
    close_system(mdl, 0);
end
new_system(mdl);
blk = [mdl '/' d.Name];
add_block([lib '/' d.Name], blk, 'Position', [120 60 310 210]);
set_param(blk, 'LinkStatus', 'none');
note = Simulink.Annotation(mdl, sprintf(['%s\nCopiare il blocco nel proprio modello e ' ...
    'collegare A(x), B(x), Q(x), R(x).\nDoppio clic: parametri, aiuto e informazioni.'], d.Title));
note.Position = [120 240 520 290];
save_system(mdl, fullfile(dirBlocchi, [mdl '.slx']));
close_system(mdl, 0);
end

function aggiungi_parametro(mk, p, evaluate, container)
args = {'Type', p.Type, 'Name', p.Name, 'Prompt', p.Prompt, 'Value', p.Value, ...
        'Evaluate', evaluate, 'Tunable', 'off'};
if strcmp(p.Type, 'popup')
    args = [args, {'TypeOptions', p.Options}];
end
if ~isempty(container)
    args = [args, {'Container', container}];
end
mk.addParameter(args{:});
end
