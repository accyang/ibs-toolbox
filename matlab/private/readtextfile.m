function [text, encoding] = readtextfile(filename, encoding)
% text of a file as a character vector
%
% encoding 'auto' (default): a byte-order mark decides (UTF-8, UTF-16, UTF-32); without one, the
% text is UTF-8 if the bytes are valid UTF-8, and otherwise it is read in the system's encoding,
% as fopen chooses it, with a warning (ibs:encoding). Any other value is used as the encoding.
% Big5 (also cp950, windows-950) is Microsoft's code page 950.
% The Python version (ibs._readtext) follows the same rule.

fid = fopen(filename, 'r');
if fid < 0
    error('ibs:file', 'Cannot open %s', filename);
end
bytes = fread(fid, inf, 'uint8=>uint8')';
fclose(fid);

if nargin < 2 || isempty(encoding) || strcmpi(encoding, 'auto')
    n = numel(bytes);
    if n == 0
        text = ''; encoding = 'UTF-8';
        return
    elseif n >= 4 && isequal(bytes(1:4), uint8([255 254 0 0]))
        encoding = 'UTF-32LE'; bytes = bytes(5:end);
    elseif n >= 4 && isequal(bytes(1:4), uint8([0 0 254 255]))
        encoding = 'UTF-32BE'; bytes = bytes(5:end);
    elseif n >= 3 && isequal(bytes(1:3), uint8([239 187 191]))
        encoding = 'UTF-8'; bytes = bytes(4:end);
    elseif isequal(bytes(1:min(2,n)), uint8([255 254]))
        encoding = 'UTF-16LE'; bytes = bytes(3:end);
    elseif isequal(bytes(1:min(2,n)), uint8([254 255]))
        encoding = 'UTF-16BE'; bytes = bytes(3:end);
    elseif isequal(unicode2native(native2unicode(bytes, 'UTF-8'), 'UTF-8'), bytes)
        encoding = 'UTF-8';
    else
        % not UTF-8: the system's encoding
        fid = fopen(filename, 'r');
        [~, ~, ~, encoding] = fopen(fid);
        text = fread(fid, inf, '*char')';
        fclose(fid);
        [~, name, ext] = fileparts(filename);
        warning('ibs:encoding', ['%s%s is not UTF-8: read in the system encoding (%s). ' ...
            'Give the encoding to make the result the same on every computer.'], name, ext, encoding);
        return
    end
    text = native2unicode(bytes, encoding);
else
    key = lower(strrep(encoding, '_', '-'));
    if any(strcmp(key, {'big5', 'x-big5', 'csbig5', 'cp950', 'ms950', 'windows-950', 'x-windows-950'}))
        encoding = 'Big5';
    elseif any(strcmp(key, {'utf8', 'utf-8', 'cp65001'}))
        encoding = 'UTF-8';
    elseif ~isempty(regexp(key, '^(ms|cp|x-windows-)[0-9]+$', 'once'))
        encoding = ['windows-' regexprep(key, '^[^0-9]+', '')];
    end
    text = native2unicode(bytes, encoding);
    if ~isempty(text) && text(1) == char(65279)
        text = text(2:end);
    end
end
if size(text, 1) > 1
    text = text';
end
