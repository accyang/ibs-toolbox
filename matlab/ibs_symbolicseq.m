% calculate information-based similarity index between two symbolic sequences
%
% Syntax: d = ibs_symbolicseq(symbolicseq1,symbolicseq2,m,random_rank)
%
% Input Arguments:
% symbolicseq1, symbolicseq2: symbolic sequences (from readsignal): character vectors or cell arrays of words
% m: m-bit word (i.e., windows length of m-tuple symbolic sequences)
% random_rank: an integer number of ensemble of assigning random rank number to those words with same frequency.
%              if random_rank = 0 (default), the algorithm keeps the original rank order (ascending word order).
%
% Output Arguments
% d: distance or dis-similarity (with random_rank > 0, the mean over the ensemble)
%
% Examples
% d = ibs_symbolicseq(symbolicseq1,symbolicseq2,8,0)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.ibs_symbolicseq).
%          The fourth argument may be left out (random_rank = 0).
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function d = ibs_symbolicseq(symbolicseq1,symbolicseq2,m,random_rank)

if nargin<4 || isempty(random_rank)
    random_rank = 0;
end

if random_rank == 0
    
    % calculate word rank order frequency table
    wrf1 = wrf(symbolicseq1,m,0);
    wrf2 = wrf(symbolicseq2,m,0);
   
    % obtain information-based similarity index between two time series 
    d = ibs(wrf1,wrf2);
    
else
    
    % initiate ensemble vector
    dm = zeros(random_rank,1);
    
    % loop for rank shuffling
    for i = 1:random_rank
        
        % calculate word rank order frequency table
        wrf1 = wrf(symbolicseq1,m,1);
        wrf2 = wrf(symbolicseq2,m,1);
        
        % obtain information-based similarity index between two time series 
        dm(i) = ibs(wrf1,wrf2);      
    
    end
    
    % obtain mean value
    d = mean(dm);
    
end
