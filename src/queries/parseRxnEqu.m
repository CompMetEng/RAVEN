function metabolites=parseRxnEqu(equations)
% parseRxnEqu  Get all metabolite names from a cell array of equations.
%
% Parameters
% ----------
% equations : cell
%     a cell array with equation strings.
%
% Returns
% -------
% metabolites : cell
%     a unique, sorted cell array with the involved metabolites.
%
% Examples
% --------
%     metabolites = parseRxnEqu(equations);
%
% Notes
% -----
% The equations are written like:
%
%     1 A + 3 B (=> or <=>) 5 C + 2 D
%
% with a space around each arrow and plus sign and between a coefficient and
% its metabolite name. A coefficient is a plain number: in '(n-1) starch',
% '1/2 starch' and "5' adenylate" the first word is part of the name.

if ~iscell(equations)
    equations={equations};
end

metabolites={};

%Replace the the direction arrows and plus signs with a weird character
%that will be used for parsing
equations=strrep(equations,' <=> ', '€');
equations=strrep(equations,' => ', '€');
equations=strrep(equations,' + ', '€');
equations=strtrim(equations);

for i=1:numel(equations)
    %Split each equation in possible metabolites
    candidates=strtrim(regexp(equations{i},'€','split'));
    
    %If the splitting character is at the end (if exchange rxns), then an
    %empty string will exist together with the real ones. Remove it
    candidates(cellfun(@isempty,candidates))=[];
    
    %Now remove the potential coefficient before each metabolite.
    %Appended one cell at a time instead of [metabolites;x], which
    %recopies the whole (growing) array on every metabolite across every
    %equation - quadratic in the total metabolite-occurrence count.
    for j=1:numel(candidates)
        %If the metabolite has a coefficient it will look as 'number name'
        space=strfind(candidates{j},' ');

        if isempty(space)
            %Add the metabolite
            metabolites{end+1,1}=candidates{j}; %#ok<AGROW>
        else
            %The same test as in constructS
            if ~isnan(str2double(candidates{j}(1:space(1))))
                %Remove the coefficient
                metName=candidates{j}(space(1)+1:end);
                metabolites{end+1,1}=metName; %#ok<AGROW>
            else
                %The metabolite name contained spaces
                metabolites{end+1,1}=candidates{j}; %#ok<AGROW>
            end
        end
    end
end

metabolites=strtrim(metabolites);

%Upper/lower case is treated as different names. This should be checked for
%later since it's bad modelling practice
metabolites=unique(metabolites);

end
