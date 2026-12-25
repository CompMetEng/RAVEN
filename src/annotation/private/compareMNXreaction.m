function [level,assigned]=compareMNXreaction(i,r,nets,candidates,ref)
% compareMNXreaction  Match a reaction of a model with one of MNXref.
%
% The reactions match if each participant of the one can be assigned to
% another participant of the other, with the same compartments and the same
% ratio of the coefficients. The direction is free.
%
% Parameters
% ----------
% i, r : double
%     index of the reaction in nets and in ref.rxn.
% nets : struct
%     net participants of the reactions of the model, see decideMNXids.
% candidates : cell
%     per compound the entries that it can be assigned to, best first.
% ref : struct
%     the reference of loadMNXref.
%
% Returns
% -------
% level : double
%     0 no match, 1 exact, 2 H+ differs, 3 water differs. In transport H+ and
%     water are compared per compartment.
% assigned : double
%     the assigned entries, as rows of compound and entry.

level=0;
assigned=zeros(0,2);
core=nets.core(nets.first(i):nets.first(i+1)-1,:);
rows=ref.rxn.first(r):ref.rxn.first(r+1)-1;
met=ref.rxn.met(rows);
comp=ref.rxn.comp(rows);
coef=ref.rxn.coef(rows);
comps=unique(core(:,2));
mnxComps=unique(comp);
if size(core,1)~=numel(met) || numel(comps)~=numel(mnxComps) || numel(comps)>2
    return
end
orders=mnxComps';
if numel(comps)==2
    orders=[1 2;2 1];
end
n=size(core,1);
%The compounds with the fewest entries in this reaction choose first, so that
%the match does not depend on the order of the metabolites
nOptions=cellfun(@(x) sum(ismember(x,met)),reshape(candidates(core(:,1)),[],1));
if any(nOptions==0)
    return
end
[~,byOptions]=sort(nOptions);
core=core(byOptions,:);
for o=1:size(orders,1)
    [~,target]=ismember(core(:,2),comps);
    target=orders(o,target);
    for direction=[1 -1]
        entry=zeros(n,1);
        isUsed=false(n,1);
        ratio=NaN;
        for j=1:n
            options=candidates{core(j,1)};
            earlier=find(core(1:j-1,1)==core(j,1),1);
            if ~isempty(earlier)
                options=entry(earlier);
            end
            for k=1:numel(options)
                position=find(met==options(k) & comp==target(j) & ~isUsed,1);
                if ~isempty(position)
                    value=coef(position)*direction/core(j,3);
                    if value>0 && (isnan(ratio) || abs(value-ratio)<1e-6)
                        entry(j)=options(k);
                        isUsed(position)=true;
                        ratio=value;
                        break
                    end
                end
            end
            if entry(j)==0
                break
            end
        end
        if all(entry>0)
            proton=specialDifference(nets.proton{i},ref.rxn.nProton(r,:),comps,orders(o,:),ratio*direction);
            water=specialDifference(nets.water{i},ref.rxn.nWater(r,:),comps,orders(o,:),ratio*direction);
            found=1+proton+2*water;
            found=min(found,3);
            if level==0 || found<level
                level=found;
                assigned=unique([core(:,1) entry],'rows');
            end
            if level==1
                return
            end
        end
    end
end
end

function differs=specialDifference(model,mnx,comps,order,factor)
%Compare H+ or water: per compartment in transport, otherwise in total
if isscalar(comps)
    differs=abs(sum(model(:,2))*factor-sum(mnx))>1e-6;
    return
end
total=[-mnx 0];
for i=1:size(model,1)
    position=order(comps==model(i,1));
    if isempty(position)
        position=3;
    end
    total(position)=total(position)+model(i,2)*factor;
end
differs=any(abs(total)>1e-6);
end
