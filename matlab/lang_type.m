% determine language type of a given text
%
% Syntax: lang = lang_type(text)
%
% Input Arguments:
% text: input text (character vector)
%
% Output Arguments
% lang: 0: alphabet-based language (English or others)
%       1: character-based language (Chinese/Japanese/Korean)
%       The median character code decides: above 591 and up to 40959 is character-based.
%
% Examples
% lang = lang_type(text)
%
% Ver 1.0: Albert C. Yang, MD, PhD 2014/5/10
% Margret and H. A. Rey Institute for Nonlinear Dynamics in Medicine,
% Beth Israel Deaconess Medical Center/Harvard Medical School
% Boston, Massachusetts, USA
% Email: accyang@nycu.edu.tw
% Ver 2.0: 2026/12/25. Unchanged. Same results as the Python version (ibs.lang_type).

function lang = lang_type(text)

% convert text tp decimal coding or words
dtext = double(text);

% obtain mean value of distribution of decimal coding
langc = median(dtext);

% default value
lang = 0;

% Check if text is alphabet based language
if (langc>=65) & (langc<=591) % English/Alphbet based language
    lang = 0;
end

% Check if text is character based language
if (langc>591) & (langc<=40959) % character (Chinese/Japanese/Korean) based language
    lang = 1;
end
