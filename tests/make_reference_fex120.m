function make_reference_fex120(toolboxdir, exampledir)
% Reference outputs of the ORIGINAL toolbox (File Exchange 46691, version 1.2.0) on its own examples.
%
%   make_reference_fex120(toolboxdir, exampledir)
%
%   toolboxdir   folder holding the original functions (ibs\main of the File Exchange package)
%   exampledir   the package's example folder (heartrate, 16 texts demo, ctext, etext, mtDNA)
%
% Writes reference/reference_fex120.mat beside this file. The tests of both versions of this release
% (test_ibs.py, test_ibs.m) compare against it. Needs the Bioinformatics Toolbox (fastaread), as the original does.
% The numbers depend on the text encoding MATLAB chooses for files that are not UTF-8 (the system encoding); the
% stored file was made with MATLAB R2026a on Windows with Big5 as the system encoding.

here = fileparts(mfilename('fullpath'));
old = path; c1 = onCleanup(@() path(old)); addpath(toolboxdir);
cwd = pwd; c2 = onCleanup(@() cd(cwd));
R = struct(); R.matlab_version = version; t00 = tic;
fid = fopen(fullfile(toolboxdir, 'ibs.m')); [~, ~, ~, R.system_encoding] = fopen(fid); fclose(fid);
tmp = fopen(tempname, 'w'); fwrite(tmp, uint8([65 233 66])); nm = fopen(tmp); fclose(tmp);
fid = fopen(nm); [~, ~, ~, R.system_encoding] = fopen(fid); fclose(fid); delete(nm);

% ---- 1. distance matrices with the toolbox defaults (the manual's tutorials), and what each file was read as
sets = {'heartrate','*.txt'; 'x16texts','*.txt'; 'ctext','*.txt'; 'etext','*.txt'; 'mtDNA','*.fasta'};
dirs = {'heartrate'; '16 texts demo'; 'ctext'; 'etext'; 'mtDNA'};
for k = 1:size(sets,1)
    cd(fullfile(exampledir, dirs{k})); t0 = tic;
    [~, dm, sname] = evalc('ibs_distancematrix(sets{k,2})'); %#ok<ASGLU>
    R.(['dm_' sets{k,1}]) = dm; R.(['sname_' sets{k,1}]) = sname;
    files = dir(sets{k,2}); n = numel(files);
    typ = zeros(n,1); nsym = zeros(n,1); lang = zeros(n,1); seqhash = cell(n,1); rawhash = cell(n,1);
    for i = 1:n
        typ(i) = checkfiletype(files(i).name);
        [s, lang(i)] = readsignal(files(i).name, typ(i));
        nsym(i) = numel(s);
        if iscell(s), u = uint16(strjoin(s(:)', char(10))); else, u = uint16(s(:)'); end
        seqhash{i} = sha256hex(u);
        rawhash{i} = '';
        if typ(i) == 1, rawhash{i} = sha256hex(uint16(fileread(files(i).name))); end
    end
    R.(['type_' sets{k,1}]) = typ; R.(['nsym_' sets{k,1}]) = nsym; R.(['lang_' sets{k,1}]) = lang;
    R.(['seqhash_' sets{k,1}]) = seqhash; R.(['rawhash_' sets{k,1}]) = rawhash;
    fprintf('%s: default distance matrix and file fingerprints, %.0f s\n', dirs{k}, toc(t0));
end

% ---- 2. heart rate: other parameters, tables, random ranks, non-randomness
cd(fullfile(exampledir, 'heartrate'));
[~, R.dm_heartrate_m6]      = evalc('ibs_distancematrix(''*.txt'', 0, 0, 6, 0)');
[~, R.dm_heartrate_len3000] = evalc('ibs_distancematrix(''*.txt'', 0, 3000, 8, 0)');
rng(123, 'twister');
[~, R.dm_heartrate_m10_rr3] = evalc('ibs_distancematrix(''*.txt'', 0, 0, 10, 3)');
s1 = readsignal('Y01_NN.txt'); s2 = readsignal('CHF01_NN.txt');
w1 = wrf(s1, 8, 0); w2 = wrf(s2, 8, 0);
R.wrf_Y01_m8_words = w1(:,1); R.wrf_Y01_m8_p = cell2mat(w1(:,2)); R.wrf_Y01_m8_rank = cell2mat(w1(:,3));
R.wrf_CHF01_m8_words = w2(:,1); R.wrf_CHF01_m8_p = cell2mat(w2(:,2)); R.wrf_CHF01_m8_rank = cell2mat(w2(:,3));
R.d_Y01_CHF01_m6 = ibs(wrf(s1, 6, 0), wrf(s2, 6, 0));
R.d_Y01_CHF01_m8 = ibs(w1, w2);
rng(5, 'twister'); wr = wrf(s1, 10, 1);
R.wrf_Y01_m10_rr_words = wr(:,1); R.wrf_Y01_m10_rr_p = cell2mat(wr(:,2)); R.wrf_Y01_m10_rr_rank = cell2mat(wr(:,3));
rng(77, 'twister'); R.d_Y01_CHF01_m10_rr7 = ibs_symbolicseq(s1, s2, 10, 7);
rng(99, 'twister');
[~, R.nr_heartrate_m8_e10, R.nr_heartrate_sname] = evalc('nonrandomness(''*.txt'', 0, 8, 10)');
csv = [tempname '.csv']; wrf2csv(csv, w1); R.csv_Y01_m8 = fileread(csv); delete(csv);
fprintf('heart rate extras done (total %.0f s)\n', toc(t00));

% ---- 3. English text
cd(fullfile(exampledir, 'etext'));
[tok, lang] = readsignal('Macbeth.txt');
R.macbeth_ntok = numel(tok); R.macbeth_lang = lang; R.macbeth_head = tok(1:40);
w = wrf(tok, 1, 0);
R.wrf_macbeth_words = w(:,1); R.wrf_macbeth_p = cell2mat(w(:,2)); R.wrf_macbeth_rank = cell2mat(w(:,3));
[~, R.dm_etext_m2_len15000] = evalc('ibs_distancematrix(''*.txt'', 1, 15000, 2, 0)');
rng(31, 'twister');
[~, R.dm_etext_len5000_rr4] = evalc('ibs_distancematrix(''*.txt'', 1, 5000, 1, 4)');
fprintf('English text extras done (total %.0f s)\n', toc(t00));

% ---- 4. Chinese text
cd(fullfile(exampledir, 'ctext'));
[seq, lang] = readsignal('Seg1-10.txt');
R.seg1_nsym = numel(seq); R.seg1_lang = lang; R.seg1_head = double(seq(1:40));
w = wrf(seq, 1, 0);
R.wrf_seg1_words = w(:,1); R.wrf_seg1_p = cell2mat(w(:,2)); R.wrf_seg1_rank = cell2mat(w(:,3));
[~, R.dm_ctext_m2_len20000] = evalc('ibs_distancematrix(''*.txt'', 1, 20000, 2, 0)');
rng(3, 'twister');
[~, R.nr_ctext_seg1_m2_e3] = evalc('nonrandomness(''Seg1-10.txt'', 1, 2, 3)');
fprintf('Chinese text extras done (total %.0f s)\n', toc(t00));

% ---- 5. mitochondrial DNA
cd(fullfile(exampledir, 'mtDNA'));
seq = readsignal('Human.fasta');
R.human_nsym = numel(seq); R.human_head = seq(1:60);
w = wrf(seq, 3, 0);
R.wrf_human_m3_words = w(:,1); R.wrf_human_m3_p = cell2mat(w(:,2)); R.wrf_human_m3_rank = cell2mat(w(:,3));
[~, R.dm_mtDNA_m5] = evalc('ibs_distancematrix(''*.fasta'', 2, 0, 5, 0)');
rng(11, 'twister');
[~, R.nr_mtDNA_m3_e5] = evalc('nonrandomness(''*.fasta'', 2, 3, 5)');
fprintf('mtDNA extras done (total %.0f s)\n', toc(t00));

R.total_seconds = toc(t00);
if ~exist(fullfile(here, 'reference'), 'dir'), mkdir(fullfile(here, 'reference')); end
save(fullfile(here, 'reference', 'reference_fex120.mat'), '-struct', 'R', '-v7');
fprintf('saved reference_fex120.mat (%d fields) in %.0f s\n', numel(fieldnames(R)), toc(t00));
end

function h = sha256hex(u16)
% SHA-256 of the UTF-16 code units (little-endian bytes), as lower-case hex
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(uint16(u16(:)'), 'uint8'));
h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end
