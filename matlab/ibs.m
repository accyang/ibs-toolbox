% calculate information-based similarity index between two word rank order frequency tables
%
% Syntax: d = ibs(wrf1,wrf2)
%
% Input Arguments:
% wrf1, wrf2: word rank order frequency tables of given symbolic sequences
%             (cell tables from wrf, or numerical arrays [word probability rank]).
%
% Output Arguments
% d: distance or dis-similarity
%
% Examples
% symbolicseq1 = readsignal('Y01_NN.txt');
% symbolicseq2 = readsignal('CHF01_NN.txt');
% wrf1 = wrf(symbolicseq1,6,0);
% wrf2 = wrf(symbolicseq2,6,0);
% d = ibs(wrf1,wrf2);
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.ibs). The number of shared
%          words is the number of table rows: length() gave 3 when one or two words were shared.
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function d = ibs(wrf1,wrf2)

% find intersect (shared word) by both word rand-order frequency tables
[sw,ia,ib] = intersect(wrf1(:,1),wrf2(:,1));
    
% reform word rank order frequency table according to shared word
wrf1 = wrf1(ia,:);
wrf2 = wrf2(ib,:);
    
% total number of words or m-tuple binary words
n = size(wrf1,1);
if n == 0 
    error('No word was identified in word rank-order frequency table');
end

% calculate rank difference between to word rank order frequency table
if iscell(wrf1) | iscell(wrf2)
    rankdiff = abs(cell2mat(wrf1(:,3))-cell2mat(wrf2(:,3)));
else
    rankdiff = abs(wrf1(:,3)-wrf2(:,3));
end

% calculate shannon entropy
if iscell(wrf1) | iscell(wrf2)
    h1 = -cell2mat(wrf1(:,2)).*log(cell2mat(wrf1(:,2)));
    h2 = -cell2mat(wrf2(:,2)).*log(cell2mat(wrf2(:,2)));
else
    h1 = -wrf1(:,2).*log(wrf1(:,2));
    h2 = -wrf2(:,2).*log(wrf2(:,2));
end    
h1(isnan(h1)) = 0;
h2(isnan(h2)) = 0;

% determine weighting factor F
fshannon = h1 + h2;

% obtain information-based similarity index between two time series
d = sum(rankdiff.*fshannon)/sum(fshannon)/n;
