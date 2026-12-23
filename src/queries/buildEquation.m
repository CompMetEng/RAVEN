function equationString=buildEquation(mets,stoichCoeffs,isrev)
% buildEquation  Construct single equation string for a given reaction.
%
% Parameters
% ----------
% mets : cell
%     metabolites involved in the reaction.
% stoichCoeffs : double
%     vector with the corresponding stoichiometric coefficients, of the same
%     length as mets. Negative coefficients are reactants and positive
%     coefficients are products.
% isrev : logical
%     true if the reaction is reversible (written with "<=>"), false if it
%     is irreversible (written with "=>").
%
% Returns
% -------
% equationString : char
%     the equation as a string.
%
% Examples
% --------
%     equationString = buildEquation(mets, stoichCoeffs, isrev);

mets=convertCharArray(mets);
if ~isnumeric(stoichCoeffs)
    EM = 'stoichCoeffs must be a numeric vector';
    error('RAVEN:badInput', '%s', EM);
elseif ~islogical(isrev)
    EM = 'isrev must be a logical';
    error('RAVEN:badInput', '%s', EM);
elseif length(mets) ~= length(stoichCoeffs)
    EM = 'lengths of mets and stoichCoeffs should be the same';
    error('RAVEN:badInput', '%s', EM);
end

%Reactant half:
reactants       = mets(stoichCoeffs<0);
reactantsCoeffs = abs(stoichCoeffs(stoichCoeffs<0));
reactantsEqn    = concatenateEquation(reactants,reactantsCoeffs);

%Product half:
products       = mets(stoichCoeffs>0);
productsCoeffs = abs(stoichCoeffs(stoichCoeffs>0));
productsEqn    = concatenateEquation(products,productsCoeffs);

%Full equation:
if isrev
    equationString = [reactantsEqn ' <=> ' productsEqn];
else
    equationString = [reactantsEqn ' => ' productsEqn];
end

end

function eqn = concatenateEquation(mets,stoichCoeffs)
%This function concatenates metabolites and stoich. coefficients to form
%either the left or right side of the rxn equation
eqn = '';
for i = 1:length(stoichCoeffs)
    if i == 1
        plusString='';
    else
        plusString=' + ';
    end
    stoich = stoichCoeffs(i);
    if stoich == 1
        stoich = '';
    else
        stoich = [coefficientText(full(stoich)) ' '];
    end
    eqn = [eqn plusString stoich mets{i}];
end
end

function txt = coefficientText(value)
%The shortest of 15 and 17 digits that gives the same number when it is read
txt = sprintf('%.15g',value);
if str2double(txt) ~= value
    txt = sprintf('%.17g',value);
end
end
