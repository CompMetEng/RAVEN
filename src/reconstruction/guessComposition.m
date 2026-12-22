function [model, guessedFor, couldNotGuess]=guessComposition(model, varargin)
% guessComposition  Guess the composition of metabolites without one.
%
% Derives the elemental composition of metabolites without a formula from the
% reactions they participate in, and writes it to the metFormulas field.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% printResults : logical
%     true if the predicted compositions are printed (default true).
%
% Returns
% -------
% model : struct
%     a model structure with the predicted formulas added to metFormulas, for
%     all metabolites that share the metabolite name. Existing formulas are not
%     changed.
% guessedFor : cell
%     metabolite names for which a composition could be guessed.
% couldNotGuess : cell
%     metabolite names, among those without a formula in the input model,
%     for which no composition could be assigned.
%
% Examples
% --------
%     [model, guessedFor, couldNotGuess] = guessComposition(model, printResults);
%
% Notes
% -----
% If one of the metabolites with the same name has a formula, the others get
% that formula. Otherwise, a metabolite's composition can only be resolved
% from a reaction in which every other participating metabolite has a known
% composition; the function repeats this until no further metabolites can be
% resolved. Reactions with one metabolite, such as exchange reactions, give no
% information. It requires that the existing compositions and reactions are
% correct. If a metabolite would need different compositions in different
% reactions, or a negative number of atoms in a reaction, the function issues
% a warning and assigns no composition to that metabolite, so the warnings
% can also be used to check a model for such inconsistencies. Completion
% without warnings does not show that the pre-existing compositions are
% correct.

p=parseRAVENargs(varargin, {'printResults',true});
printResults=p.printResults;

%Composition should be independent of compartment, so metabolites are grouped
%by name
nMets=numel(model.mets);
[names,~,nameIndex]=unique(model.metNames);
copies=accumarray(nameIndex(:),(1:nMets)',[],@(x) {sort(x)});
hasFormula=~cellfun(@isempty,model.metFormulas(:));
originalMissing=names(unique(nameIndex(~hasFormula)));
guessedFor={};

%Copy the formula of a metabolite with the same name
for i=reshape(intersect(nameIndex(~hasFormula),nameIndex(hasFormula)),1,[])
    withFormula=copies{i}(hasFormula(copies{i}));
    model=setFormula(model,copies{i}(~hasFormula(copies{i})),names{i},...
        model.metFormulas{withFormula(1)},printResults);
    guessedFor=[guessedFor;names(i)]; %#ok<AGROW>
end
isOpen=cellfun(@isempty,model.metFormulas(:));

[elements,atoms,exitFlag]=parseFormulas(model.metFormulas,true,false);
S=sparse(double(model.S));
inRxn=double(S~=0);
nInRxn=full(sum(inRxn,1));
nUnknown=full(sum(inRxn(exitFlag~=1,:),1));

while true
    %The reactions in which one metabolite is unknown, and has no formula
    rxns=find(nUnknown==1 & nInRxn>1);
    openMets=find(isOpen);
    [row,col,coeffs]=find(S(openMets,rxns));
    if isempty(row)
        break
    end
    rxns=rxns(col(:));
    mets=openMets(row(:));
    
    %The composition that balances each of these reactions. The rows of
    %unknown metabolites in atoms are zero. Ignore round off errors from
    %stoichiometries with many decimals
    balance=full(-(S(:,rxns)'*atoms))./coeffs(:);
    balance(abs(balance)<10^-8)=0;
    
    rxnNames=nameIndex(mets);
    for i=reshape(unique(rxnNames),1,[])
        solutions=balance(rxnNames==i,:);
        comp=solutions(1,:);
        isOpen(copies{i})=false;
        isConsistent=all(solutions(:)>=0) && all(all(abs(bsxfun(@minus,solutions,comp))<10^-6));
        if ~isConsistent
            EM=['Could not predict composition for "' names{i} '" due to inconsistencies'];
            warning('RAVEN:warning', '%s', EM);
        elseif any(comp)
            model=setFormula(model,copies{i},names{i},getCompString(elements,comp),printResults);
            guessedFor=[guessedFor;names(i)]; %#ok<AGROW>
            atoms(copies{i},:)=repmat(comp,numel(copies{i}),1);
            nUnknown=nUnknown-full(sum(inRxn(copies{i},:),1));
        end
    end
end

couldNotGuess=setdiff(originalMissing,guessedFor);
end

function model=setFormula(model,mets,name,formula,printResults)
model.metFormulas(mets)={formula};
if printResults==true
    fprintf('Predicted composition for "%s" to be %s\n',name,formula);
end
end

%Helper function for getting the composition string
function str=getCompString(elements,comp)
str='';

for i=1:numel(comp)
    if comp(i)~=0
        %Without exponent, which formulas do not support
        number=regexprep(sprintf('%.8f',comp(i)),'\.?0+$','');
        if strcmp(number,'1')
            number='';
        end
        str=[str elements.abbrevs{i} number]; %#ok<AGROW>
    end
end
end
