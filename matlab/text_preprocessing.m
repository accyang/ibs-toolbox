% preprocessing text to word composition by removing space and punctuation
%
% Syntax: ptext = text_preprocessing(text,lang_id)
%
% Input Arguments:
% text: input text (character vector)
% lang_id: language type (alphabet or character based language)
%          0: Alphabet language (English and others): upper case; every character that is not a
%             letter (codes 65-90, 97-122, 192-591) separates words
%          1: Character-based language (Chinese/Japanese/Korean): only the characters with
%             codes 19968 to 40959 are kept
%          3: every character that is not a letter is removed, case kept
%          Can be obtained by lang_type routine
%
% Output Arguments
% ptext: output of processed text: a cell array of words (lang_id 0) or a character vector (1, 3)
%
% Examples
% ptext = text_preprocessing(text,lang_id)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Unchanged. Same results as the Python version (ibs.text_preprocessing).
%
% Reference
% 1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK: Linguistic analysis of the human heartbeat using frequency and rank order statistics. Phys Rev Lett 2003, 90: 108103.
% 2. Yang AC, Peng C-K, Yien H-W, Goldberger AL: Information categorization approach to literary authorship disputes. Physica A 2003, 329: 473-483.
% 3. Yang AC, Goldberger AL, Peng CK: Genomic Classification Using a New Information-Based Similarity Index: Application to the SARS Coronavirus. J Comput Biol 2005 Oct; 12(8):1103-16.

function ptext = text_preprocessing(text,lang_id)

n = length(text);

if lang_id == 0 % English/Alphabet characters
    
    % uppercase
    text = upper(text);
    
    % remove non-alphabet characeters
    alphab = double(text);
    alphab(find(alphab < 65)) = 32;
    alphab(find(alphab > 90 & alphab < 97)) = 32;
    alphab(find(alphab > 122 & alphab < 192)) = 32;
    alphab(find(alphab > 591)) = 32;
    splits = textscan(char(alphab)','%s','delimiter',' ');
    splits = splits{1};
    ptext = splits(~cellfun('isempty',splits));
    
end

if lang_id == 1 % Chinese/Japanese/Korean characters
    
    % find non-chinese/japanese/korean characters (range 19968 - 40959)
    cjk = double(text);
    cjk(find(cjk<19968)) = 0;
    cjk(find(cjk>40959)) = 0;
    ptext = text(find(cjk>0));
    %ptext = cellstr(ptext);
    
end

if lang_id == 3 % Remove punctuation and space
    
    % remove all non alphabet char
    alphab = double(text);
    alphab(find(alphab < 65)) = 32;
    alphab(find(alphab > 90 & alphab < 97)) = 32;
    alphab(find(alphab > 122 & alphab < 192)) = 32;
    alphab(find(alphab > 591)) = 32;
    alphab(find(alphab == 32)) = [];
    ptext = char(alphab);
    
end
