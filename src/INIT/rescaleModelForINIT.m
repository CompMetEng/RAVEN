function model=rescaleModelForINIT(model, varargin)
% rescaleModelForINIT  Rescale a model to avoid large stoichiometric differences.
%
% Rescales the stoichiometric matrix for the MILP problem in ftINIT to reduce
% differences in flux magnitudes between reactions. Such differences cause,
% among other effects, difficulties with the tolerances for integer variables.
% In each reaction, each coefficient with an absolute value above
% maxStoichDiff times the smallest absolute coefficient of the reaction is
% set to that limit (keeping its sign). The reaction is then multiplied by a
% factor that sets the mean absolute coefficient to 1.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% maxStoichDiff : double
%     largest allowed ratio between the largest and the smallest absolute
%     stoichiometric coefficient in a reaction (default 25).
%
% Returns
% -------
% model : struct
%     the rescaled model structure.

p=parseRAVENargs(varargin, {'maxStoichDiff',25});
maxStoichDiff=p.maxStoichDiff;

%Limit the coefficients of each reaction to maxStoichDiff times its smallest one
[i,j,v]=find(model.S);
i=i(:); j=j(:); v=v(:);
nRxns=size(model.S,2);
smallest=accumarray(j,abs(v),[nRxns 1],@min);
v=sign(v).*min(abs(v),maxStoichDiff*smallest(j));

%Scale each reaction so that its mean absolute coefficient is 1
rxnScales=accumarray(j,1,[nRxns 1])./accumarray(j,abs(v),[nRxns 1]);
scaledS=sparse(i,j,v.*rxnScales(j),size(model.S,1),nRxns);
if ~issparse(model.S)
    scaledS=full(scaledS);
end
model.S=scaledS;
end
