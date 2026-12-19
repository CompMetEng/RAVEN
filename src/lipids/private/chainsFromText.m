function chains = chainsFromText(text)
% chainsFromText  Split the text of a chain configuration, for example '16:0;18:1', into a cell row.
%
% An empty chain (an unoccupied position) is kept as ''. Empty text gives {}.
%
% Parameters
% ----------
% text : char
%     chain labels separated by ';'.
%
% Returns
% -------
% chains : cell
%     one char per position.

if isempty(text)
    chains = {};
else
    chains = strsplit(text, ';', 'CollapseDelimiters', false);
end
end
