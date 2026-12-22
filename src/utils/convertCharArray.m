function inputConverted = convertCharArray(funcInput)
% convertCharArray  Ensure input is a cell array of character vectors.
%
% Converts the input to a cell array of character vectors. A string array
% gives one element per string. A single character vector gives a cell
% array with one element. An empty input gives [].
%
% Parameters
% ----------
% funcInput : char or cell or string
%     function input that should be checked.
%
% Returns
% -------
% inputConverted : cell
%     cell array of character vectors, or [] if funcInput is empty.
%
% Examples
% --------
%     inputConverted = convertCharArray(funcInput);

if ~isempty(funcInput)
    if ischar(funcInput)
        inputConverted = {funcInput};
    elseif isstring(funcInput)
        inputConverted = cellstr(funcInput);
    elseif ~iscell(funcInput) || ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), funcInput(:)))
        error('RAVEN:badInput', '%s', [inputname(1) ' should be a (cell array of) character vector(s)'])
    else
        inputConverted = cellfun(@char, funcInput, 'UniformOutput', false);
    end
else
    inputConverted=[];
end
end

