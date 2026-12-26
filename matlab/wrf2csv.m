% save word rank order frequency table to a CSV file
%
% Syntax: wrf2csv(filename,wrf)
%
% Input Arguments:
% filename: CSV filename to be saved
% wrf: word rank-order frequency table (cell table from the function wrf)
%
% Output Arguments
% CSV file (UTF-8), in rank order: "word",probability,rank
%
% Examples
% symbolicseq = readsignal('Macbeth.txt');
% w = wrf(symbolicseq,1,0);
% wrf2csv('WRF_Macbeth.CSV',w)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/21
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same file as the Python version (ibs.wrf2csv). The file is written as
%          UTF-8; tables of one or two words are written correctly (length() gave 3).

function wrf2csv(filename,wrf)

% sort according to rank before saving
swrf = sortrows(wrf,3);

% save word rank order frequency table to csv file
fid = fopen(filename,'w','n','UTF-8');
for i=1:size(swrf,1)
    
    s = [char(34) swrf{i,1} char(34) ',' num2str(swrf{i,2}) ',' num2str(swrf{i,3})];
    
    fprintf(fid,'%s\n',s);

end
fclose(fid);
