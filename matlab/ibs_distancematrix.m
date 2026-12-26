% calculating pairwise distance matrix (information-based similarity index) of a generic set of input files
%
% Syntax: [dm sname] = ibs_distancematrix(signalfile)
%         [dm sname] = ibs_distancematrix(signalfile,type)
%         [dm sname] = ibs_distancematrix(signalfile,type,lengthlimit)
%         [dm sname] = ibs_distancematrix(signalfile,type,lengthlimit,m)
%         [dm sname] = ibs_distancematrix(signalfile,type,lengthlimit,m,random_rank)
%         [dm sname] = ibs_distancematrix(signalfile,type,lengthlimit,m,random_rank,encoding)
%
% Input Arguments:
% signalfile: search term of filename (e.g., '*.txt', '*.fasta' or 'data\*.txt');
%             can be time series or symbolic sequences. A folder alone takes all its files.
% type: 0: one-dimensional time series
%       1: written text in all languages
%       2: genetic sequence in FASTA file format
%       9: automatic identification of the type of every file
%       unspecified: identified from the first file
% lengthlimit: limit the length of symbolic sequences being analyzed (default: 0 - use full length)
% m: m-bit word (i.e., windows length of m-tuple sequences)
%    (default: 8 - time series; 1 - written text; 3 - genetic sequence)
% random_rank: an integer number of ensemble of assigning random rank number to those words with same frequency.
%    (default: 0 - keep original rank order)
% encoding: encoding of text files (default 'auto', see readsignal)
%
% Output Arguments
% dm: output of pairwise distance matrix
% sname: output of sequence name extracted from filename
%
% Examples
% [dm sname] = ibs_distancematrix('*.txt');
% [dm sname] = ibs_distancematrix('*.txt',0,0,6,0);     % time series, 6-tuple words
% [dm sname] = ibs_distancematrix('*.txt',0,0,3,100);   % 3-tuple words, rank shuffling (100 times)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.ibs_distancematrix), also with
%          random_rank for the same seed. The search term may hold a folder. Every file is read
%          once. A lengthlimit beyond the length of a sequence is reported by name.
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function [dm, sname] = ibs_distancematrix(signalfile,type,lengthlimit,m,random_rank,encoding)

% processing input parameteres
if nargin<1 || isempty(signalfile)==1
    error('Please specify part of filename for signalfile');
end
if nargin<6 || isempty(encoding)==1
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
if nargin<3 || isempty(lengthlimit)==1
    lengthlimit = 0;
end
if nargin<4 || isempty(m)==1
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
if nargin<5 || isempty(random_rank)==1
    random_rank = 0;
end

% read signal filenames and initiate distance matrix
nf = length(files);
if nf < 2
    error('At least two files needed for distance matrix computation');
end
dm = zeros(nf);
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
if random_rank == 0
    fprintf(1,'Keep original rank order\n');
else
    fprintf(1,'Shuffled rank of the words with the same frequency (%d times)\n',random_rank);
end

% read every sequence once
seq = cell(nf,1);
for i = 1:nf
    symbolicseq = readsignal(files(i).fullname,type,encoding);
    if lengthlimit > 0
        if lengthlimit > length(symbolicseq)
            error('ibs:lengthlimit','lengthlimit (%d) exceeds the length of %s (%d)', ...
                lengthlimit,files(i).name,length(symbolicseq));
        end
        symbolicseq = symbolicseq(1:lengthlimit);
    end
    seq{i} = symbolicseq;
end

% loop for calculating pairwise distance
if random_rank == 0
    w = cell(nf,1);
    for i = 1:nf
        w{i} = wrf(seq{i},m,0);
    end
end
fprintf(1,'Percent completed:');
done = 0;
for i = 1:nf
    for j = 1:i-1
        if random_rank == 0
            dm(i,j) = ibs(w{i},w{j});
        else
            dm(i,j) = ibs_symbolicseq(seq{i},seq{j},m,random_rank);
        end
        dm(j,i) = dm(i,j);
    end
    pct = 10*floor(10*i*(i-1)/(nf*(nf-1)));   % share of the pairs done, in steps of 10
    if pct > done
        done = pct;
        fprintf(1,' %d',done);
    end
end
fprintf(1,'\n');
