% mapping one dimensional time series to binary symbolic sequence
%
% Syntax: binseq = binmapping(signal)
%
% Input Arguments:
% signal: input of one-dimensional time series
%
% Output Arguments
% binseq: output of binary symbolic sequence (in char format): '1' where a value is larger
%         than the value before it, '0' otherwise
%
% Examples
% binseq = binmapping(signal)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Unchanged. Same results as the Python version (ibs.binmapping).
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.

function binseq = binmapping(signal)

% determine lenght of input signal
n = length(signal);

% initiate vector
binseq = zeros(n-1,1);

% loop for binary mapping
for i = 2:n
    
    if signal(i) > signal(i-1)
        binseq(i-1) = 1;
    end
    
end

binseq = num2str(binseq)';
