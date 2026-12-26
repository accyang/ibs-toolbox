% automatic identification of file type from the first non-empty line of a file
%
% Syntax: filetype = checkfiletype(filename)
%         filetype = checkfiletype(filename,encoding)
%
% Input Arguments:
% filename: name of the file
% encoding: encoding of a text file (default 'auto', see readsignal)
%
% Output Arguments
% filetype: 0: one-dimensional time series (the line holds numbers only)
%           1: written text
%           2: genetic sequence in FASTA format (the line begins with '>', or the
%              extension is .fa or .fasta)
%           9: binary or unknown (the line holds control characters, or the file is empty)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.checkfiletype).
%          The line is tested for numbers without str2num, which evaluated the line as a
%          MATLAB expression. A tab in the line no longer marks the file as binary.

function filetype = checkfiletype(filename,encoding)

if nargin<2 || isempty(encoding)
    encoding = 'auto';
end

% automatic identification of filetpye
filetype = -1; % initiate value
[pathstr,name,ext] = fileparts(filename); % parse filename

% read first data line of the given file
state = warning('off','ibs:encoding');
text = readtextfile(filename,encoding);
warning(state);
tline = regexp(text,'[^\r\n]+','match','once');

% test if first line contains character from binary file
bin = double(tline);
bin = find(bin < 32);
bin(double(tline(bin))==9)=[];
if isempty(tline) || ~isempty(bin)
    filetype = 9;
end
if filetype ~=9 % then the file could be a text file
    filetype = 1; % assume oridinary text file
    % test if first line is a number
    if isnumericline(tline)
        filetype = 0;
    end
    % test if first character of line has '>' or extension is fasta file
    if tline(1) == '>' | strcmp(lower(ext),'.fa') | strcmp(lower(ext),'.fasta')            
        filetype = 2;
    end
end
