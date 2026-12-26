function tf = isnumericline(tline)
% true if a line holds numbers only, separated by blanks, tabs, commas or semicolons
% (the same rule as the Python version, ibs._numeric_line)

tokens = regexp(tline, '[ \t\v\f,;]+', 'split');
tokens = tokens(~cellfun('isempty', tokens));
number = '^[+-]?([0-9]+\.?[0-9]*([eEdD][+-]?[0-9]+)?|\.[0-9]+([eEdD][+-]?[0-9]+)?|[iI][nN][fF]|[nN][aA][nN])$';
tf = ~isempty(tokens) && all(~cellfun('isempty', regexp(tokens, number, 'once')));
