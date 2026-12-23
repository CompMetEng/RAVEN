function [I, rxnNames]=getRxnsInComp(model,comp,varargin)
% getRxnsInComp  Get the reactions in a specified compartment.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% comp : char
%     the compartment id (case insensitive). An error is thrown if the id
%     does not match exactly one compartment.
%
% Name-Value Arguments
% --------------------
% includePartial : logical
%     true if reactions with metabolites in several compartments (for
%     example transport reactions) are included (default false).
%
% Returns
% -------
% I : double
%     indexes of the reactions in the compartment.
% rxnNames : cell
%     the names of these reactions.
%
% Examples
% --------
%     [I, rxnNames] = getRxnsInComp(model, comp, includePartial);

comp=char(comp);
p=parseRAVENargs(varargin, {'includePartial',false});
includePartial=p.includePartial;

J=find(ismember(upper(model.comps),upper(comp)));

if numel(J)~=1
    EM=['No unique match to compartment "' comp '"'];
    error('RAVEN:badInput', '%s', EM);
end

K=model.metComps==J; %Get all metabolites in the compartment

S=model.S~=0;

%Find the reactions which involve any of the mets
[~, I]=find(S(K,:));
I=unique(I(:));

%Then remove the ones which also include metabolites in other comps
if includePartial==false
    I=I(sum(S(:,I),1)==sum(S(K,I),1));
end
if nargout>1
    rxnNames=model.rxnNames(I);
end
end
