% generic data reader of time series, text files, or genetic sequences
%
% Syntax: [symbolicseq lang_id] = readsignal(filename)
%         [symbolicseq lang_id] = readsignal(filename,type)
%         [symbolicseq lang_id] = readsignal(filename,type,encoding)
%
% Input Arguments:
% filename: name of the file
% type: 0: one-dimensional time series
%       1: written text in all languages
%       2: genetic sequence in FASTA file format
%       3: general text, read as it is (each character is a symbol)
%       9 or unspecified: automatic identification of file type
% encoding: encoding of a text file. 'auto' (default): a byte-order mark decides (UTF-8, UTF-16);
%       without one the text is UTF-8 if the bytes are valid UTF-8, and otherwise it is read in the
%       system's encoding (with a warning, ibs:encoding). Or a name: 'UTF-8', 'Big5', 'windows-1252' ...
%
% Output Arguments
% symbolicseq: output of symbolic sequence imported from a given file:
%       time series: the binary sequence (see binmapping), a character vector
%       written text: a cell array of words (alphabet language) or a character vector of
%       characters (Chinese/Japanese/Korean), see text_preprocessing
%       genetic sequence: a character vector, in upper case
% lang_id: if file type is written language text file, the type of language
%       0: Alphabet language (English and others)
%       1: Character-based language (Chinese/Japanese/Korean)
%
% Examples
% [symbolicseq lang_id] = readsignal('signal.txt')
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/12
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same results as the Python version (ibs.readsignal).
%          Text files are decoded by one rule (see encoding); isunicode and textscanu are no
%          longer needed. FASTA files are read without the Bioinformatics Toolbox (the first
%          sequence, as fastaread returns it) and turned into upper case, as in the author's
%          copy of 2020 (the file on File Exchange kept the case).

function [symbolicseq, lang_id] = readsignal(filename,type,encoding)

% processing input parameters
if nargin<1 || exist(filename,'file')==0
    error('Please specify a valid filename');
end
if nargin<3 || isempty(encoding)
    encoding = 'auto';
end
if nargin<2 || isempty(type)==1 || type == 9   
    type = checkfiletype(filename,encoding);
end

% initiate null variables
lang_id = 0;

switch type

    case 0 % read one dimensional time series signal file
        signal = load(filename,'-ascii');
        symbolicseq = binmapping(signal);

    case 1 % read written text file in all languages
        symbolicseq = readtextfile(filename,encoding);

        % determine language type (alphabet or character based language)
        lang_id = lang_type(symbolicseq);

        % pre-processing text
        symbolicseq = text_preprocessing(symbolicseq,lang_id);

    case 2 % read genetic sequence file in fasta format
        symbolicseq = readfasta(filename);
        symbolicseq = upper(symbolicseq);

    case 3 % read general text file
        symbolicseq = readtextfile(filename,encoding);

    otherwise
        error('ibs:type','%s: binary or unknown file format',filename);

end
