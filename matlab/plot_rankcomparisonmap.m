% plot rank comparison map between two word rank order frequency tables
%
% Syntax: plot_rankcomparisonmap(wrf1,wrf2)
%         plot_rankcomparisonmap(wrf1,wrf2,maxrank)
%         [sw,r1,r2] = plot_rankcomparisonmap(wrf1,wrf2,maxrank,labels)
%
% Input Arguments:
% wrf1, wrf2: word rank order frequency tables of given symbolic sequences.
% maxrank: maximum of rank order value being limited on both x and y axis.
%          (default: 0 - plot all shared words with ranks)
%          (example: 50 - plot top 50 ranked words only)
% labels: 1 (default) - write every shared word at its place on the map
%             (a word whose rank reaches the limit of the axes is not written)
%         0 - draw a circle for every shared word instead
%
% Output Arguments
% figure; sw: the shared words; r1, r2: their ranks in the two tables
%
% Examples
% symbolicseq1 = readsignal('Y01_NN.txt');
% symbolicseq2 = readsignal('CHF01_NN.txt');
% wrf1 = wrf(symbolicseq1,6,0);
% wrf2 = wrf(symbolicseq2,6,0);
% [sw,r1,r2] = plot_rankcomparisonmap(wrf1,wrf2,0);
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/21
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Same output as the Python version (ibs.plot_rankcomparisonmap).
%          The words are written on the map, as in the author's copy of 2024 (the file on
%          File Exchange drew circles); labels = 0 draws the circles. The diagonal is drawn
%          with line(), not refline (Statistics Toolbox); maxrank may be left out.
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function [sw,r1,r2] = plot_rankcomparisonmap(wrf1,wrf2,maxrank,labels)

if nargin<3 || isempty(maxrank)
    maxrank = 0;
end
if nargin<4 || isempty(labels)
    labels = 1;
end

% find intersect (shared word) by both word rand-order frequency tables
[sw,ia,ib] = intersect(wrf1(:,1),wrf2(:,1));

% reform word rank order frequency table according to shared word
wrf1 = wrf1(ia,:);
wrf2 = wrf2(ib,:);

% get rank order data
if iscell(wrf1)
    r1 = cell2mat(wrf1(:,3));
    r2 = cell2mat(wrf2(:,3));
else
    r1 = wrf1(:,3);
    r2 = wrf2(:,3);
end

% limit of both axes
xmax = max([max(r1) max(r2)]);
if maxrank > 0 & maxrank < xmax
    xmax = maxrank;
end

% plot rank comparison map
if labels
    plot(r1,r2,'LineStyle','none','Marker','none');
    set(gca,...
        'FontUnits','points',...
        'FontWeight','normal',...
        'FontSize',14,...
        'FontName','Calibri');
    for i=1:length(r1)
        if r1(i)<xmax && r2(i)<xmax
            if iscell(sw)
                word = sw{i};
            else
                word = num2str(sw(i));
            end
            text(r1(i),r2(i),word,'FontSize',14,'Interpreter','none');
        end
    end
else
    plot(r1,r2,'o');
end
axis([0 xmax 0 xmax]);
line([0 xmax],[0 xmax]);
