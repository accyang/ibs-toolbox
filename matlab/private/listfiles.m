function [files, ext] = listfiles(signalfile)
% files matching a search term, sorted by name as dir sorts them (capitals before small
% letters); each with its name and, in the field fullname, its name with the folder
%
% The term is a file-name pattern, with or without a folder before it ('*.txt', 'data/Y*.txt'),
% or a folder alone (all its files). Wildcards (* and ?) belong to the file name, not to the
% folder. ext is the extension of the pattern, which the callers take off the names; it is
% empty when the term is a folder. The Python version (ibs._dir, ibs._names) follows the same rules.

signalfile = char(signalfile);
[folder, ~, ext] = fileparts(signalfile);
if any(folder == '*') || any(folder == '?')
    error('ibs:searchterm', 'A wildcard (* or ?) is allowed in the file name only, not in the folder: %s', signalfile);
end
files = dir(signalfile);
if ~any(signalfile == '*') && ~any(signalfile == '?') && any(strcmp({files.name}, '.'))
    folder = signalfile;        % the term is a folder: dir listed its contents
    ext = '';
end
files = files(~[files.isdir]);
if isempty(files)
    files = struct('name', {}, 'fullname', {});
    return
end
[~, order] = sort({files.name});
files = files(order);
for k = 1:numel(files)
    files(k).fullname = fullfile(folder, files(k).name);
end
