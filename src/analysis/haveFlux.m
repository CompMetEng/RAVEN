function I=haveFlux(model,varargin)
% haveFlux  Check which reactions can carry a flux.
%
% Checks which reactions can carry a (positive or negative) flux under the
% model's current bounds; other media or bounds are not explored. Unlike
% getAllowedBounds, which minimises and maximises every reaction, it tests
% many reactions with each linear program, and minimises or maximises a single
% reaction only if these tests do not settle it.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% cutOff : double
%     the absolute flux value that a reaction has to exceed to be identified
%     as carrying flux (default 10^-6).
% rxns : cell or logical or double
%     either a cell array of IDs, a logical vector with the same number of
%     elements as reactions in the model, or a vector of indexes (default
%     model.rxns). An empty cell array or mask selects none.
% seed : double
%     seed for the random number generator that shuffles the order in
%     which reactions are tested and draws the weights of the reactions that
%     are tested together. Both are then reproducible across runs (default:
%     the current rng state is left untouched).
%
% Returns
% -------
% I : logical
%     logical array with true if the corresponding reaction can carry a
%     flux under the tested bounds.
%
% Examples
% --------
%     I = haveFlux(model, cutOff, rxns);
%
% Notes
% -----
% Bounds of +/- Inf are replaced with +/- 10000 before solving.
%
% A reaction whose largest flux is below cutOff gives false, also if a model needs
% that flux: the synthesis of a vitamin can have a flux of 1e-7 at a low uptake of the
% carbon source. A lower cutOff or wider bounds include such reactions.
%
% Three tests come before the reactions are tested one by one. (1) The sum of
% the fluxes of all reactions with one direction, each counted up to a small
% cap, is maximised: if the maximum does not exceed cutOff, then none of them
% can. (2) Random sums of the fluxes of the reversible reactions are maximised
% and minimised to find those that carry flux. (3) A reversible reaction is
% blocked if its flux is a linear combination of the mass balances.
%
% Dead-end reactions are removed (simplifyModel) before solving. A dead-end
% reaction with a forced flux (lb > 0 or ub < 0) makes the model infeasible,
% but it is removed like any other dead end, so the remaining reactions are
% tested as if it were absent. A forced flux elsewhere in an infeasible
% model gives false for all reactions.

p=parseRAVENargs(varargin, {'cutOff',10^-6; 'rxns',[]; 'seed',[]});
if ~isempty(p.seed)
    rng(p.seed);
end
cutOff=p.cutOff;
rxns=p.rxns;
if isempty(cutOff)
    cutOff=10^-6;
end
if isequal(rxns,[])
    rxns=model.rxns;
elseif ~islogical(rxns) && ~isnumeric(rxns)
    rxns=convertCharArray(rxns);
end

%This is since we're maximizing for the sum of fluxes, which isn't possible
%when there are infinite bounds
model.lb(model.lb==-inf)=-10000;
model.ub(model.ub==inf)=10000;

%Get the reaction IDs. A bit of an awkward way, but fine.
indexes=getIndexes(model,rxns,'rxns');
rxns=model.rxns(indexes);

%First remove all dead-end reactions
smallModel=simplifyModel(model,false,false,true,true);

%Nothing is left to solve when every reaction is a dead end, and reactions
%without metabolites are limited by their bounds only
if isempty(smallModel.rxns) || isempty(smallModel.mets)
    I=ismember(rxns,smallModel.rxns(smallModel.ub>cutOff | smallModel.lb<-cutOff));
    return
end

%Get the indexes of the reactions in the connected model
indexes=getIndexes(smallModel,intersect(smallModel.rxns,rxns),'rxns');
mixIndexes=indexes(randperm(numel(indexes)));

%Testing together needs several larger problems, which only pays off when there
%are more than a few reactions to test
if numel(mixIndexes)>10
    [hasFlux,toTest]=testTogether(smallModel,cutOff);
else
    hasFlux=false(numel(smallModel.rxns),1);
    toTest=[smallModel.ub>cutOff smallModel.lb<-cutOff];
end

%Loop through and maximize then minimize each rxn if it does not already
%have a flux
Z=zeros(numel(smallModel.rxns),1);
hsSolOut=[];
directions=[1 -1];
for i=1:2
    for j=mixIndexes(:)'
        if ~hasFlux(j) && toTest(j,i)
            smallModel.c=Z;
            smallModel.c(j)=directions(i);
            [sol, hsSolOut]=solveLP(smallModel,0,[],hsSolOut);
            if ~isempty(sol.x)
                hasFlux(abs(sol.x)>cutOff)=true;
            end
        end
    end
end

I=ismember(rxns,smallModel.rxns(hasFlux));
end

function [hasFlux,toTest]=testTogether(model,cutOff)
%Test all reactions with as few linear programs as possible. toTest has one row
%per reaction and is true for the directions (forward, backward) that these
%programs leave open, unless hasFlux is true.
nRxns=numel(model.rxns);

%A metabolite with a range for its net production has that as a variable
isOpen=find(any(model.b~=0,2));
A=sparse(model.S);
I=speye(size(A,1));
A=[A -I(:,isOpen)];
lb=[model.lb(:);model.b(isOpen,1)];
ub=[model.ub(:);model.b(isOpen,end)];
nVars=numel(lb);
hasFlux=false(nVars,1);
toTest=[ub>cutOff lb<-cutOff];
isBlocked=lb==0 & ub==0;

%Variables with one direction. A maximum of the sum that does not exceed cutOff
%proves that no single one can, so the program is repeated until that happens
direction=zeros(nVars,1);
direction(lb>=0 & ub>cutOff)=1;
direction(ub<=0 & lb<-cutOff)=-1;
cap=min(max(10*cutOff,1e-3),max(abs(lb),abs(ub)));
while true
    k=find(direction~=0 & ~hasFlux);
    if isempty(k)
        break;
    end
    n=numel(k);
    %Variables [x;z] with z<=direction*x and 0<=z<=cap; the sum of z is maximised
    prob=lpProblem([A sparse(size(A,1),n);sparse(1:n,k,direction(k),n,nVars) -speye(n)], ...
        [lb;zeros(n,1)],[ub;cap(k)],[zeros(nVars,1);-ones(n,1)]);
    prob.csense(size(A,1)+1:end)='G';
    res=optimizeProb(prob,[],false);
    if strcmp(res.status,'infeasible') && isInfeasible(A,lb,ub)
        toTest(:)=false;
        break;
    elseif res.stat~=1
        break;
    end
    hasFlux=hasFlux | abs(res.full(1:nVars))>cutOff;
    total=sum(res.full(nVars+1:end));
    if total<=cutOff
        toTest(k,:)=false;
        isBlocked(k)=total<=1e-8;
        break;
    elseif ~any(hasFlux(k))
        break;
    end
end

%Reversible reactions. Any solution with a flux settles its reactions
while true
    nFound=nnz(hasFlux);
    k=find(toTest(1:nRxns,1) & toTest(1:nRxns,2) & ~hasFlux(1:nRxns));
    if isempty(k)
        break;
    end
    c=zeros(nVars,1);
    c(k)=(1+rand(numel(k),1)).*sign(rand(numel(k),1)-0.5);
    for s=[1 -1]
        res=optimizeProb(lpProblem(A,lb,ub,s*c),[],false);
        if strcmp(res.status,'infeasible') && isInfeasible(A,lb,ub)
            toTest(:)=false;
        elseif res.stat>0
            hasFlux=hasFlux | abs(res.full)>cutOff;
        end
    end
    %A few reactions are found faster one by one, with a hot start
    if nnz(hasFlux)-nFound<10
        break;
    end
end

%The flux of reaction k is zero in every solution if the unit vector of k is a
%linear combination y of the rows of A, leaving out the blocked variables
k=find(toTest(1:nRxns,1) & toTest(1:nRxns,2) & ~hasFlux(1:nRxns));
if numel(k)>10
    isFree=find(~isBlocked);
    M=A(:,isFree)';
    if size(M,1)==size(M,2)
        M(:,end+1)=0; %least squares also for a square matrix
    end
    [~,position]=ismember(k,isFree);
    E=sparse(position,1:numel(k),1,numel(isFree),numel(k));
    warnState=warning('off','MATLAB:rankDeficientMatrix');
    restoreWarning=onCleanup(@() warning(warnState));
    y=M\E;
    %The largest flux that remains possible: the residual at the bounds of the
    %variables, and mass balances that hold within the solver tolerance
    limit=max(abs(lb(isFree)),abs(ub(isFree)));
    isProven=full(limit'*abs(E-M*y))+full(sum(abs(y),1))*1e-8<cutOff;
    toTest(k(isProven),:)=false;
end

hasFlux=hasFlux(1:nRxns);
toTest=toTest(1:nRxns,:);
end

function tf=isInfeasible(A,lb,ub)
%A solver can report a badly scaled problem as infeasible by mistake. The problem
%without objective and additional rows confirms it
res=optimizeProb(lpProblem(A,lb,ub,zeros(numel(lb),1)),[],false);
tf=strcmp(res.status,'infeasible');
end

function prob=lpProblem(A,lb,ub,c)
%Minimise c'*x with A*x=0
prob.A=A;
prob.a=A;
prob.b=zeros(size(A,1),1);
prob.c=c;
prob.lb=lb;
prob.ub=ub;
prob.osense=1;
prob.csense=repmat('E',1,size(A,1));
prob.vartype=repmat('C',1,size(A,2));
end
