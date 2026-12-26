% word rank order frequency analysis
%
% Syntax: w = wrf(symbolicseq,m,random_rank)
%
% Input Arguments:
% symbolicseq: symbolic sequence imported from readsignal or other symbolic sequence handling function:
%              a character vector (each character is a symbol) or a cell array of words (each word is a symbol).
% m: m-bit word (i.e., windows length of m-tuple sequences)
%    (default: 8 - time series; 1 - written text; 3 - genetic sequence)
% random_rank: Assigning random rank number to those words with the same frequency.
%              Default: 0 - keep original rank order
%              1 - shuffle rank order for those words with the same frequency
%
% Output Arguments
% w: word rank order frequency table
%    First column: words in cell string format
%    Second column: normalized occurrence (or probability)
%    Third column: rank order (between 1 and number of total unique words)
%
% Examples
% symbolicseq = readsignal('Y01_NN.txt');
% w = wrf(symbolicseq,4,1)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.wrf), also with random_rank
%          when both use the same seed: rng(seed,'twister') here, ibs.rng(seed) there.
%          The third argument may be left out (random_rank = 0).
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function w = wrf(symbolicseq,m,random_rank)

if nargin<3 || isempty(random_rank)
    random_rank = 0;
end

% determine total number of possible m-tuple words and initiate word rank-order frequency table
totalw = length(symbolicseq)-m+1;
wlist = cell(totalw,1);

% loop for generating m-tuple words using sliding window
if ischar(symbolicseq)
    for i = 1:totalw
        wlist{i} = symbolicseq(i:i+m-1);
    end
else
    if m == 1
        wlist = symbolicseq;
    else
        for i = 1:totalw
            tempstr = '';
            for j=1:m
                 tempstr = [tempstr symbolicseq{i+j-1} char(32)];
            end
            wlist{i} = tempstr(1:end-1);
        end
    end
end

% find unique element in word (decimal) array
[uw,~,idx] = unique(wlist);
    
% count occurence of each word
occrw = accumarray(idx, 1, [], @sum);
    
% create word rank-order frequency table
nw = length(uw);
w = cell(nw,3);
w(:,1) = uw;
w(:,2) = num2cell(occrw);

% sort according to frequency
w(:,2) = num2cell(-cell2mat(w(:,2)));
if random_rank > 0
    r = rand(nw,1)/10;
    w(:,2) = num2cell(cell2mat(w(:,2)) - r);
end
w = sortrows(w,2);
w(:,2) = num2cell(abs(fix(cell2mat(w(:,2))))); % convert occurences back to integer number

% assign rank order
w(:,3) = num2cell(1:1:nw);

% sort back according to decimal word order
w = sortrows(w,1);

% convert occurences to probability
w(:,2) = num2cell(cell2mat(w(:,2))/totalw);
