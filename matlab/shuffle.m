function s=shuffle(x,c)

% Syntax: s=shuffle(x,c)
%
% Makes c shuffled surrogates of a time series or a symbolic sequence x.
%
% s is the shuffled time series (or symbolic sequence), one surrogate per column.
% x is the original time series (or symbolic sequence).
% c is the number of surrogates.
%
% References:
%
% Theiler J, Galdrikian B, Longtin A, Eubank S, Farmer D J (1992): Using 
% Surrogate Data to Detect Nonlinearity in Time Series. In Nonlinear Modeling
% and Forecasting, eds. Casdagli M & Eubank S. 163-188. Addison-Wesley
%
% Theiler J, Eubank S,Galdrikian B, Longtin A,  Farmer D J (1992): Testing
% for nonlinearity in time series: the method of surrogate data. Physica D
% 58: 77-94
% 
% Alexandros Leontitsis
% Department of Education
% University of Ioannina
% 45110 - Dourouti
% Ioannina
% Greece
%
% University e-mail: me00743@cc.uoi.gr
% Lifetime e-mail: leoaleq@yahoo.com
% Homepage: http://www.geocities.com/CapeCanaveral/Lab/1421
%
% 12 Apr 2001.
% 
% -------------------------------------------------------------------------
%
% Third-party code in the IBS toolbox: this function is from the Chaotic Systems
% Toolbox by Alexandros Leontitsis (MATLAB Central File Exchange 1597), named
% above, and is included with his permission.
%
% Modified by Dr. Albert C. Yang for general use of calculating non-randomness
% in information categorization method (12 May 2014)
%
% Ver 2.0: 2026/12/25. The random order is written out as the order that sorts n
% uniform numbers. This is what randperm(n) returns (checked in MATLAB R2026a),
% so the surrogates are unchanged, and the Python version (ibs.shuffle) gives
% the same ones for the same seed: rng(seed,'twister') here, ibs.rng(seed) there.
%
% -------------------------------------------------------------------------

n = length(x);

for i=1:c
    
    % Make a random vector with indices up to n
    [~,s1] = sort(rand(1,n));
    
    % Shuffle the original x with respect to s1
    s(:,i) = x(s1);
    
end
