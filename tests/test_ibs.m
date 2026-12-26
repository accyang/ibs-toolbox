function ok = test_ibs(exampledir)
% Tests of the MATLAB version of the toolbox.
%
%   test_ibs               the cases shared with the Python version (reference/cross_vectors.json,
%                          answers computed by the Python version)
%   test_ibs(exampledir)   also the outputs of the original toolbox (File Exchange 46691, v1.2.0) on its
%                          own examples (reference/reference_fex120.mat); exampledir is the example
%                          folder of that package. The stored outputs were made on a computer whose
%                          system encoding is Big5; elsewhere the files that are not UTF-8 are read
%                          differently and those comparisons are expected to differ.
%
% Returns true if every check passes, and raises an error otherwise.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'matlab'));
state = warning; cw = onCleanup(@() warning(state));
warning('off', 'ibs:encoding'); warning('off', 'ibs:fasta');
tol = 1e-12;
npass = 0; nfail = 0; nskip = 0; worst = 0; failed = {};

    function check(label, pass, d)
        if nargin > 2 && ~isempty(d), worst = max(worst, d); end
        if pass, npass = npass + 1; else, nfail = nfail + 1; failed{end+1} = label; fprintf('  FAILED: %s\n', label); end
    end
    function [pass, d] = near(a, b)
        a = double(a(:)); b = double(b(:));
        if numel(a) ~= numel(b), pass = false; d = Inf; return, end
        if isempty(a), pass = true; d = 0; return, end
        d = max(abs(a - b)); pass = d <= tol;
    end
    function pass = samestr(a, b)
        pass = (isempty(a) && isempty(b)) || (ischar(a) && ischar(b) && strcmp(a(:)', b(:)'));
    end
    function pass = samecell(a, b)
        if isempty(a) && isempty(b), pass = true; return, end
        if ischar(a), a = {a}; end
        if ischar(b), b = {b}; end
        pass = iscell(a) && iscell(b) && numel(a) == numel(b) && isequal(a(:), b(:));
    end

% ------------------------------------------------------------------ 1. cases shared with the Python version
J = jsondecode(fileread(fullfile(here, 'reference', 'cross_vectors.json')));
tmp = tempname; mkdir(tmp); ct = onCleanup(@() rmdir(tmp, 's'));
for k = 1:numel(J.files)
    f = J.files(k); if iscell(J.files), f = J.files{k}; end
    p = fullfile(tmp, strrep(f.name, '/', filesep));
    if ~exist(fileparts(p), 'dir'), mkdir(fileparts(p)); end
    fid = fopen(p, 'w'); fwrite(fid, uint8(f.bytes)); fclose(fid);
end
cases = J.cases; if ~iscell(cases), cases = num2cell(cases); end
bmp = char([1:55295, 57344:65535]);
for k = 1:numel(cases)
    c = cases{k};
    label = sprintf('case %d %s', k, c.fn);
    if isfield(c, 'platform') && strcmp(c.platform, 'windows') && ~ispc, nskip = nskip + 1; continue, end
    if isfield(c, 'seed') && ~isempty(c.seed), rng(c.seed, 'twister'); end
    try
        switch c.fn
            case 'binmapping'
                check(label, samestr(binmapping(c.signal), c.expected));
            case 'wrf'
                w = wrf(c.seq, c.m, c.random_rank);
                [p2, d] = near(cell2mat(w(:,2)), c.expected.prob);
                check([label ' ' c.name], samecell(w(:,1), c.expected.words) && p2 && isequal(cell2mat(w(:,3)), c.expected.rank(:)), d);
            case 'ibs_symbolicseq'
                if ischar(c.expected)
                    try, ibs_symbolicseq(c.a, c.b, c.m, c.random_rank); check(label, false); catch, check(label, true); end
                else
                    [p1, d] = near(ibs_symbolicseq(c.a, c.b, c.m, c.random_rank), c.expected); check(label, p1, d);
                end
            case 'ibs_numeric'
                [p1, d] = near(ibs(c.wrf1, c.wrf2), c.expected); check(label, p1, d);
            case 'shuffle'
                s = shuffle(c.x, c.c);
                switch c.kind
                    case 'numeric', check(label, isequal(s, c.expected));
                    case 'char',    check(label, isequal(cellstr(s')', c.expected(:)'));
                    case 'cell'
                        p1 = true; for q = 1:c.c, p1 = p1 && samecell(s(:,q), c.expected{q}); end
                        check(label, p1);
                end
            case 'lang_type'
                check([label ' ' c.name], lang_type(c.text) == c.expected);
            case 'text_preprocessing'
                out = text_preprocessing(c.text, c.lang_id);
                if c.lang_id == 0, check([label ' ' c.name], samecell(out, c.expected)); else, check([label ' ' c.name], samestr(out, c.expected)); end
            case 'text_preprocessing_bmp'
                out = text_preprocessing(bmp, c.lang_id);
                if iscell(out), n = numel(out); out = strjoin(out(:)', char(10)); else, n = numel(out); end
                check(sprintf('%s lang %d', label, c.lang_id), n == c.expected_n && strcmp(sha256hex(out), c.expected_sha));
            case 'checkfiletype'
                check([label ' ' c.file], checkfiletype(fullfile(tmp, c.file)) == c.expected);
            case 'readsignal'
                [s, lang] = readsignal(fullfile(tmp, c.file), c.type, c.encoding);
                if iscell(c.expected) || (isempty(c.expected) && iscell(s)), p1 = samecell(s, c.expected); else, p1 = samestr(s, c.expected); end
                check(sprintf('%s %s', label, c.file), p1 && lang == c.expected_lang);
            case 'ibs_distancematrix'
                pattern = fullfile(tmp, strrep(c.pattern, '/', filesep));
                if ischar(c.expected)   % an error is expected
                    try, evalc('ibs_distancematrix(pattern, c.type, c.lengthlimit, c.m, c.random_rank)'); p1 = false; catch, p1 = true; end
                    check([label ' ' c.pattern], p1);
                else
                    [~, dm, sname] = evalc('ibs_distancematrix(pattern, c.type, c.lengthlimit, c.m, c.random_rank)');
                    [p1, d] = near(dm, c.expected); check([label ' ' c.pattern], p1 && samecell(sname, c.expected_sname), d);
                end
            case 'nonrandomness'
                pattern = fullfile(tmp, strrep(c.pattern, '/', filesep));
                [~, nr, sname] = evalc('nonrandomness(pattern, c.type, c.m, c.ensemble)');
                [p1, d] = near(nr, c.expected); check([label ' ' c.pattern], p1 && samecell(sname, c.expected_sname), d);
            case 'wrf2csv'
                csv = fullfile(tmp, 'w.csv'); wrf2csv(csv, wrf(c.seq, c.m, 0));
                fid = fopen(csv, 'r'); b = fread(fid, inf, 'uint8=>uint8')'; fclose(fid);
                check(label, strcmp(native2unicode(b, 'UTF-8'), c.expected));
            case {'plot', 'plot_numeric'}
                if strcmp(c.fn, 'plot'), w1 = wrf(c.a, c.m, 0); w2 = wrf(c.b, c.m, 0); else, w1 = c.wrf1; w2 = c.wrf2; end
                fig = figure('Visible', 'off');
                try
                    [sw, r1, r2] = plot_rankcomparisonmap(w1, w2, c.maxrank, c.labels);
                    t = findobj(gca, 'Type', 'text'); drawn = cell(numel(t), 1);
                    for q = 1:numel(t)
                        p = get(t(q), 'Position'); drawn{q} = sprintf('%s|%d|%d', get(t(q), 'String'), p(1), p(2));
                    end
                    close(fig);
                catch err
                    close(fig); rethrow(err);
                end
                if iscell(sw), p1 = samecell(sw, c.expected_sw); else, p1 = isequal(sw(:), c.expected_sw(:)); end
                check(label, p1 && isequal(r1(:), c.expected_r1(:)) && isequal(r2(:), c.expected_r2(:)) && samecell(sort(drawn), c.expected_texts));
            case 'printed'
                pattern = fullfile(tmp, strrep(c.pattern, '/', filesep));
                if strcmp(c.call, 'ibs_distancematrix')
                    out = evalc('ibs_distancematrix(pattern, c.type, c.lengthlimit, c.m, c.random_rank);');
                else
                    out = evalc('nonrandomness(pattern, c.type, c.m, c.ensemble);');
                end
                check([label ' ' c.call ' ' c.pattern], strcmp(out, c.expected));
            otherwise
                check([label ' (unknown case)'], false);
        end
    catch err
        check(sprintf('%s raised: %s', label, err.message), false);
    end
end
fprintf('shared cases: %d passed, %d failed; largest numerical difference %.2e\n', npass, nfail, worst);
if nskip > 0, fprintf('%d cases for Windows were not run on this system\n', nskip); end

% ------------------------------------------------------------------ 2. the original toolbox's outputs
if nargin > 0 && ~isempty(exampledir)
    n0 = npass + nfail; f0 = nfail; worst = 0;
    R = load(fullfile(here, 'reference', 'reference_fex120.mat'));
    sets = {'heartrate','*.txt'; 'x16texts','*.txt'; 'ctext','*.txt'; 'etext','*.txt'; 'mtDNA','*.fasta'};
    dirs = {'heartrate'; '16 texts demo'; 'ctext'; 'etext'; 'mtDNA'};
    for k = 1:size(sets,1)
        pattern = fullfile(exampledir, dirs{k}, sets{k,2});
        [~, dm, sname] = evalc('ibs_distancematrix(pattern)');
        [p1, d] = near(dm, R.(['dm_' sets{k,1}])); check([dirs{k} ': distance matrix, defaults'], p1, d);
        check([dirs{k} ': names'], samecell(sname, R.(['sname_' sets{k,1}])));
        files = dir(pattern); n = numel(files); typ = zeros(n,1); nsym = zeros(n,1); lang = zeros(n,1); h = cell(n,1);
        for i = 1:n
            f = fullfile(files(i).folder, files(i).name);
            typ(i) = checkfiletype(f); [s, lang(i)] = readsignal(f, typ(i)); nsym(i) = numel(s);
            if iscell(s), s = strjoin(s(:)', char(10)); end
            h{i} = sha256hex(s);
        end
        check([dirs{k} ': file types'], isequal(typ, R.(['type_' sets{k,1}])));
        check([dirs{k} ': language types'], isequal(lang, R.(['lang_' sets{k,1}])));
        check([dirs{k} ': numbers of symbols'], isequal(nsym, R.(['nsym_' sets{k,1}])));
        check([dirs{k} ': symbolic sequences'], isequal(h, R.(['seqhash_' sets{k,1}])));
    end
    H = fullfile(exampledir, 'heartrate', '*.txt');
    [~, dm] = evalc('ibs_distancematrix(H, 0, 0, 6, 0)'); [p1, d] = near(dm, R.dm_heartrate_m6); check('heartrate m=6', p1, d);
    [~, dm] = evalc('ibs_distancematrix(H, 0, 3000, 8, 0)'); [p1, d] = near(dm, R.dm_heartrate_len3000); check('heartrate lengthlimit 3000', p1, d);
    rng(123, 'twister'); [~, dm] = evalc('ibs_distancematrix(H, 0, 0, 10, 3)'); [p1, d] = near(dm, R.dm_heartrate_m10_rr3); check('heartrate m=10, 3 random ranks', p1, d);
    s1 = readsignal(fullfile(exampledir, 'heartrate', 'Y01_NN.txt')); s2 = readsignal(fullfile(exampledir, 'heartrate', 'CHF01_NN.txt'));
    w1 = wrf(s1, 8, 0); w2 = wrf(s2, 8, 0);
    check('wrf Y01 m=8', isequal(w1(:,1), R.wrf_Y01_m8_words) && isequal(cell2mat(w1(:,2)), R.wrf_Y01_m8_p) && isequal(cell2mat(w1(:,3)), R.wrf_Y01_m8_rank));
    check('wrf CHF01 m=8', isequal(w2(:,1), R.wrf_CHF01_m8_words) && isequal(cell2mat(w2(:,2)), R.wrf_CHF01_m8_p) && isequal(cell2mat(w2(:,3)), R.wrf_CHF01_m8_rank));
    [p1, d] = near(ibs(wrf(s1, 6, 0), wrf(s2, 6, 0)), R.d_Y01_CHF01_m6); check('ibs Y01-CHF01 m=6', p1, d);
    [p1, d] = near(ibs(w1, w2), R.d_Y01_CHF01_m8); check('ibs Y01-CHF01 m=8', p1, d);
    rng(5, 'twister'); wr = wrf(s1, 10, 1); check('wrf Y01 m=10 random ranks', isequal(wr(:,1), R.wrf_Y01_m10_rr_words) && isequal(cell2mat(wr(:,3)), R.wrf_Y01_m10_rr_rank));
    rng(77, 'twister'); [p1, d] = near(ibs_symbolicseq(s1, s2, 10, 7), R.d_Y01_CHF01_m10_rr7); check('ibs_symbolicseq m=10, 7 random', p1, d);
    rng(99, 'twister'); [~, nr] = evalc('nonrandomness(H, 0, 8, 10)'); [p1, d] = near(nr, R.nr_heartrate_m8_e10); check('nonrandomness heartrate', p1, d);
    csv = [tempname '.csv']; wrf2csv(csv, w1); t = fileread(csv); delete(csv); check('wrf2csv Y01 m=8', strcmp(t, R.csv_Y01_m8));
    E = fullfile(exampledir, 'etext');
    [tok, lang] = readsignal(fullfile(E, 'Macbeth.txt')); check('Macbeth words', numel(tok) == R.macbeth_ntok && lang == R.macbeth_lang && isequal(tok(1:40), R.macbeth_head));
    w = wrf(tok, 1, 0); check('wrf Macbeth', isequal(w(:,1), R.wrf_macbeth_words) && isequal(cell2mat(w(:,2)), R.wrf_macbeth_p) && isequal(cell2mat(w(:,3)), R.wrf_macbeth_rank));
    P = fullfile(E, '*.txt');
    [~, dm] = evalc('ibs_distancematrix(P, 1, 15000, 2, 0)'); [p1, d] = near(dm, R.dm_etext_m2_len15000); check('etext m=2, lengthlimit 15000', p1, d);
    rng(31, 'twister'); [~, dm] = evalc('ibs_distancematrix(P, 1, 5000, 1, 4)'); [p1, d] = near(dm, R.dm_etext_len5000_rr4); check('etext lengthlimit 5000, 4 random', p1, d);
    C = fullfile(exampledir, 'ctext');
    [seq, lang] = readsignal(fullfile(C, 'Seg1-10.txt')); check('Seg1-10 characters', numel(seq) == R.seg1_nsym && lang == R.seg1_lang && isequal(double(seq(1:40)), R.seg1_head));
    w = wrf(seq, 1, 0); check('wrf Seg1-10', isequal(w(:,1), R.wrf_seg1_words) && isequal(cell2mat(w(:,3)), R.wrf_seg1_rank));
    P = fullfile(C, '*.txt');
    [~, dm] = evalc('ibs_distancematrix(P, 1, 20000, 2, 0)'); [p1, d] = near(dm, R.dm_ctext_m2_len20000); check('ctext m=2, lengthlimit 20000', p1, d);
    P = fullfile(C, 'Seg1-10.txt'); rng(3, 'twister'); [~, nr] = evalc('nonrandomness(P, 1, 2, 3)'); [p1, d] = near(nr, R.nr_ctext_seg1_m2_e3); check('nonrandomness Seg1-10', p1, d);
    D = fullfile(exampledir, 'mtDNA');
    seq = readsignal(fullfile(D, 'Human.fasta')); check('Human.fasta', numel(seq) == R.human_nsym && strcmp(seq(1:60), R.human_head));
    w = wrf(seq, 3, 0); check('wrf Human m=3', isequal(w(:,1), R.wrf_human_m3_words) && isequal(cell2mat(w(:,3)), R.wrf_human_m3_rank));
    P = fullfile(D, '*.fasta');
    [~, dm] = evalc('ibs_distancematrix(P, 2, 0, 5, 0)'); [p1, d] = near(dm, R.dm_mtDNA_m5); check('mtDNA m=5', p1, d);
    rng(11, 'twister'); [~, nr] = evalc('nonrandomness(P, 2, 3, 5)'); [p1, d] = near(nr, R.nr_mtDNA_m3_e5); check('nonrandomness mtDNA', p1, d);
    fprintf('original toolbox (File Exchange v1.2.0) outputs: %d passed, %d failed; largest numerical difference %.2e\n', ...
        npass + nfail - n0 - (nfail - f0), nfail - f0, worst);
end

ok = nfail == 0;
fprintf('%d of %d checks passed\n', npass, npass + nfail);
if ~ok
    error('ibs:test', '%d checks failed: %s', nfail, strjoin(failed(1:min(end,5)), '; '));
end
end

function h = sha256hex(text)
% SHA-256 of the UTF-16 code units (little-endian bytes) of a character vector, as lower-case hex
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(uint16(text(:)'), 'uint8'));
h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end
