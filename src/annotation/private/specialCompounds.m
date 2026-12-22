function [isProton,isWater]=specialCompounds(compounds)
% specialCompounds  Find H+ and water, which have fixed MetaNetX entries.
%
% Parameters
% ----------
% compounds : struct
%     with the fields name and formula, see collectMNXinput. A compound without
%     formula is recognised by its name alone.
%
% Returns
% -------
% isProton, isWater : logical
%     one element per compound.

name=lower(compounds.name);
matches=@(pattern) ~cellfun(@isempty,regexp(cellstr(name),pattern,'once'));
hasFormula=@(formulas) cellfun(@(f) any(ismember(f,formulas)),compounds.formula);
hasNone=cellfun(@isempty,compounds.formula);
isProton=(hasFormula(["H" "H1"]) & matches('\<h\+|proton|hydron|hydrogen ion|^h$')) | ...
    (hasNone & matches('^(h\+|h\(\+\)|proton|hydron|hydrogen ion)$'));
isWater=(hasFormula(["H2O" "H2O1"]) & contains(name,["h2o" "water"])) | (hasNone & matches('^(h2o|water)$'));
end
