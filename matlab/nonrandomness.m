% calculate nonrandomness index from a generic set of input files
%
% Syntax: [nr sname] = nonrandomness(signalfile)
%         [nr sname] = nonrandomness(signalfile,type)
%         [nr sname] = nonrandomness(signalfile,type,m)
%         [nr sname] = nonrandomness(signalfile,type,m,ensemble)
%         [nr sname] = nonrandomness(signalfile,type,m,ensemble,encoding)
%
% Input Arguments:
% signalfile: search term of filename (e.g., '*.txt', '*.fasta' or 'data\*.txt').
%             A folder alone takes all its files.
% type: 0: one-dimensional time series
%       1: written text in all languages
%       2: genetic sequence in FASTA file format
%       unspecified: identified from the first file
% m: m-bit word (i.e., windows length of m-tuple sequences)
%    (default: 8 - time series; 1 - written text; 3 - genetic sequence)
% ensemble: an integer number of shuffled surrogate (default: 100)
% encoding: encoding of text files (default 'auto', see readsignal)
%
% Output Arguments
% nr: output of nonrandomness index (vector array): the mean distance between each sequence
%     and its shuffled surrogates
% sname: output of sequence name extracted from filename
%
% Examples
% [nr sname] = nonrandomness('*.txt',0,6,100)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.nonrandomness) for the same
%          seed: rng(seed,'twister') here, ibs.rng(seed) there. The search term may hold a folder.
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function [nr, sname] = nonrandomness(signalfile,type,m,ensemble,encoding)

% processing input parameteres
if nargin<1 || isempty(signalfile)==1
    error('Please specify part of filename for signalfile');
end
if nargin<5 || isempty(encoding)==1
    encoding = 'auto';
end
[files, ext] = listfiles(signalfile);
if nargin<2 || isempty(type)==1
    if length(files)>0
        type = checkfiletype(files(1).fullname,encoding);
    else
        error('No file was found');
    end
end
if nargin<3 || isempty(m)==1
    switch type
        case 0
            m = 8;
        case 1
            m = 1;
        case 2
            m = 3;
        otherwise
            m = 1;
    end
end
if nargin<4 || isempty(ensemble)==1
    ensemble = 100;
end

% read signal filenames and initiate distance matrix
nf = length(files);
nr = zeros(nf,1);
sname = {files.name}';
sname = strrep(sname,ext,'');

% print parameters
fprintf(1,'Identified a total of %d files\n',nf);
switch type
    case 0
        fprintf(1,'The input file type is time series\n');
    case 1
        fprintf(1,'The input file type is ordinary text file\n');
    case 2
        fprintf(1,'The input file type is genetic fasta file\n');
    otherwise
        fprintf(1,'The input file is binary or unknown file format\n');
end
fprintf(1,'Using %d-tuple (gram) word(s)\n',m);

% loop for calculating non-randomness index
fprintf(1,'Percent completed:');
done = 0;
for i=1:nf
    
    symbolicseq1 = readsignal(files(i).fullname,type,encoding);
    
    % obtain randomly shuffled surrogate
    if type == 0
        signal = load(files(i).fullname,'-ascii');
        s = shuffle(signal,ensemble);
    else
        s = shuffle(symbolicseq1,ensemble);
    end

    % initate vectors
    nrm = zeros(ensemble,1);

    % obtain word-rank order frequency table for input time series
    wrf1 = wrf(symbolicseq1,m,0);

    % loop for ensemble
    for j = 1:ensemble
    
        % obtain word-rank order frequency table for shuffled time series
        if type == 0
            stemp = binmapping(s(:,j));
            wrf2  = wrf(stemp,m,0);
        else
            wrf2  = wrf(s(:,j)',m,0);
        end    
    
        % calculate distance between original and shuffled time series
        nrm(j) = ibs(wrf1,wrf2);
    
    end

    % obtain mean 
    nr(i) = mean(nrm);

    pct = 10*floor(10*i/nf);   % share of the files done, in steps of 10
    if pct > done
        done = pct;
        fprintf(1,' %d',done);
    end

end
fprintf(1,'\n');
