function closedModel=closeModel(model)
% closeModel  Add boundary metabolites to exchange reactions.
%
% Adds a compartment "b" (boundary) and boundary metabolites in it for the reactions
% that have metabolites on one side only (exchange, sink and demand reactions). The
% boundary metabolite takes part in the reaction with the coefficient 1 or -1 and is
% marked as unconstrained in model.unconstrained. Boundary metabolites that the model
% already has keep their mark, and an existing compartment "b" is used, so closing a
% model twice changes nothing. Reactions with one metabolite get the boundary metabolite "<id>_b" with
% the annotation of that metabolite; reactions of the same metabolite share it. A
% reaction with several metabolites gets "<reaction id>_b" without annotation.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Returns
% -------
% closedModel : struct
%     an updated model structure with boundary metabolites added.
%
% Examples
% --------
%     closedModel = closeModel(model);

if ~isfield(model,'unconstrained')
    model.unconstrained=zeros(numel(model.mets),1);
end
closedModel=model;
boundaryComp=find(strcmp(model.comps,'b'),1);
if isempty(boundaryComp)
    closedModel=extendModelFields(model,'comp',0);
    boundaryComp=numel(closedModel.comps);
    closedModel.comps{end}='b';
    if isfield(closedModel,'compNames')
        closedModel.compNames{end}='boundary';
    end
end

%A boundary/exchange/sink/demand reaction has metabolites on only one side, same
%definition as getExchangeRxns: no substrates or no products. The coefficient
%magnitudes do not matter, so a scaled sink such as "2 A =>" and a
%multi-metabolite one-sided reaction such as "0.5 A + 0.5 B =>" are both
%boundary reactions.
nMets=numel(model.mets);
hasProducts=full(any(model.S>0,1))';
hasSubstrates=full(any(model.S<0,1))';
exchRxns=find(hasProducts~=hasSubstrates);
if isempty(exchRxns)
    return
end

%A single metabolite names and annotates the boundary metabolite. Several
%metabolites have no single one to copy, so each such reaction has its own
%boundary metabolite, named after the reaction.
[metIdx,rxnIdx]=find(model.S(:,exchRxns));
nInRxn=accumarray(rxnIdx(:),1,[numel(exchRxns) 1]);
source=nMets+(1:numel(exchRxns))';
isSingle=nInRxn==1;
entrySingle=isSingle(rxnIdx(:));
source(rxnIdx(entrySingle))=metIdx(entrySingle);
[boundary,firstRxn,newIdx]=unique(source,'stable');
fromMet=boundary<=nMets;
boundary(~fromMet)=0;
newMets=nMets+(1:numel(boundary))';

closedModel=extendModelFields(closedModel,'met',boundary);
closedModel.mets(newMets(fromMet))=strcat(model.mets(boundary(fromMet)),'_b');
closedModel.mets(newMets(~fromMet))=strcat(model.rxns(exchRxns(firstRxn(~fromMet))),'_b');
if isfield(model,'metNames')
    closedModel.metNames(newMets(~fromMet))=closedModel.mets(newMets(~fromMet));
end
if isfield(model,'metFrom')
    closedModel.metFrom(newMets)={''};
end
closedModel.metComps(newMets)=boundaryComp;
closedModel.unconstrained(newMets)=1;
closedModel.b(newMets,:)=0;
if isfield(model,'metCharges')
    closedModel.metCharges(newMets(~fromMet))=0;
end

%The coefficient balances the sign of the populated side: consumed by a
%reaction that produces metabolites, and the reverse
coeffs=ones(numel(exchRxns),1);
coeffs(hasProducts(exchRxns))=-1;
closedModel.S=[model.S;sparse(newIdx,exchRxns,coeffs,numel(boundary),numel(model.rxns))];
end
