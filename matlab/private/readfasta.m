function [seq, header] = readfasta(filename)
% the first sequence of a FASTA file, as fastaread (Bioinformatics Toolbox) returns it:
% the lines after the first '>' line, each trimmed and joined, up to the next '>' line or
% the first empty line. The Python version (ibs._readfasta) follows the same rule.

text = readtextfile(filename, 'windows-1252');
lines = strtrim(regexp(text, '\r\n|\n|\r', 'split'));
heads = find(strncmp(lines, '>', 1));
[~, name, ext] = fileparts(filename);
if isempty(heads)
    error('ibs:fasta', '%s%s is not a FASTA file: no line begins with ''>''', name, ext);
end
last = numel(lines);
if numel(heads) > 1
    warning('ibs:fasta', '%s%s holds %d sequences; only the first is read', name, ext, numel(heads));
    last = heads(2) - 1;
end
header = lines{heads(1)}(2:end);
parts = {};
for i = heads(1)+1:last
    if isempty(lines{i})
        break
    end
    parts{end+1} = lines{i}; %#ok<AGROW>
end
seq = strtrim([parts{:}]);
if isempty(seq)
    seq = '';
end
