function writeMNXreview(file,model,compounds,equations,result,mets,rxns,decisions,ref)
% writeMNXreview  Write the page on which open MetaNetX ids are decided.
%
% The page is one .html file that works without a server. It shows a card per
% compound and reaction that needs a decision, and saves the decisions as the
% file that assignMetaNetXIDs reads.
%
% Parameters
% ----------
% file : char
%     name of the .html file.
% model, compounds, equations, result, mets, rxns, ref
%     the variables of these names in assignMetaNetXIDs.
% decisions : table
%     earlier decisions. The page adds the new ones to them.

inRxn=find(ref.chem.inRxn & ref.chem.name~="");
nameOf=containers.Map(cellstr(ref.chem.id(inRxn)),cellstr(ref.chem.name(inRxn)));
cards=[metCards(compounds,equations,result,mets,nameOf,ref);rxnCards(equations,rxns,nameOf,ref)];
writeReviewPage(file,model,cards,decisions,ref);
end

function cards=metCards(compounds,equations,result,mets,nameOf,ref)
rows=find(mets.needsDecision);
[~,first]=unique(mets.compound(rows),'stable');
rows=rows(first);
labels=["ChEBI" "KEGG" "BiGG" "HMDB" "LIPID MAPS" "MetaCyc" "SEED" "structure" "name" "similar name"];
net=result.net;
E=sparse(repeatRows((1:numel(ref.rxn.id))',ref.rxn.nMet),ref.rxn.met,1,numel(ref.rxn.id),numel(ref.chem.id)); %reactions x entries
%Reactions that would get an id once this compound has one
isOpen=~result.written;
nOpen=accumarray(net.rxn,isOpen(net.core(:,1)),[numel(net.compared) 1]);
isWaiting=cellfun(@numel,result.rxn.match)==1 & ~result.rxn.written & nOpen==1;
cards=cell(numel(rows),1);
weight=zeros(numel(rows),2);
for i=1:numel(rows)
    row=mets(rows(i),:);
    c=row.compound;
    in=unique(net.rxn(net.core(:,1)==c));
    current=find(ref.chem.id==extractBefore(row.current+";",";"));
    named=reshape(find(result.channel{9}(c,:)),[],1);
    entries=unique([result.entry(c)*double(row.proposed~="");reshape(result.candidates{c}(1:min(end,5)),[],1);current;named(1:min(end,2))],'stable');
    entries=entries(entries>0);
    card=struct('type','met','name',compounds.label(c),'content',strjoin(compounds.formula{c}',"|"), ...
        'formula',strjoin(compounds.formula{c}',", "),'charge',strjoin(string(compounds.charge{c})',", "), ...
        'ids',strjoin(sort(compounds.xref{c})',", "),'mets',strjoin(mets.id(mets.compound==c)',", "), ...
        'current',row.current,'state',row.currentState,'reason',row.detail,'nReactions',row.nReactions, ...
        'isEqual',hasEqualEntries(ref,result.candidates{c},row.detail));
    card.reactions={};
    for r=in(1:min(end,3))'
        card.reactions{end+1}=struct('id',string(net.ids(r)),'text',equations(r));
    end
    card.entries=cell(numel(entries),1);
    for j=1:numel(entries)
        e=entries(j);
        isSource=cellfun(@(x) full(x(c,e))>0,result.channel);
        entry=struct('id',ref.chem.id(e),'name',ref.chem.name(e),'formula',ref.chem.formula(e),'charge',ref.chem.charge(e), ...
            'evidence',strjoin(labels(isSource),", "),'matches',full(result.votes(c,e))>0,'inReaction',ref.chem.inRxn(e), ...
            'isCurrent',ismember(e,current),'reactionId',"",'reaction',"",'mnxr',"");
        for r=in'
            m=result.rxn.match{r};
            k=m(find(any(E(m,e),2),1));
            if ~isempty(k)
                entry.reactionId=string(net.ids(r));
                entry.mnxr=ref.rxn.id(k);
                entry.reaction=namedEquation(ref,k,nameOf);
                break
            end
        end
        card.entries{j}=entry;
    end
    cards{i}=card;
    weight(i,:)=[sum(isWaiting(in)) row.nReactions];
end
[~,order]=sortrows(-weight);
cards=cards(order);
end

function cards=rxnCards(equations,rxns,nameOf,ref)
rows=find(rxns.needsDecision);
cards=cell(numel(rows),1);
for i=1:numel(rows)
    row=rxns(rows(i),:);
    ids=[row.proposed;split(row.candidates,";");extractBefore(row.current+";",";")];
    [isKnown,entries]=ismember(ids,ref.rxn.id);
    entries=unique(entries(isKnown),'stable');
    card=struct('type','rxn','name',row.id,'label',row.name,'content',equations(rows(i)),'current',row.current, ...
        'state',row.currentState,'reason',row.detail,'isEqual',hasEqualReactions(ref,split(row.candidates,";"),row.detail));
    card.entries=cell(numel(entries),1);
    for j=1:numel(entries)
        k=entries(j);
        card.entries{j}=struct('id',ref.rxn.id(k),'text',namedEquation(ref,k,nameOf),'isCurrent',row.current==ref.rxn.id(k));
    end
    cards{i}=card;
end
end

function isEqual=hasEqualEntries(ref,entries,reason)
%Whether the candidates are one compound that MNXref holds more than once: the
%same structure and stereochemistry, or the same name if a structure is missing
isEqual=false;
if ~startsWith(reason,"several entries fit") || numel(entries)<2
    return
end
key=structureKey(ref,entries);
isEqual=numel(unique(key(key~="")))<=1 && (all(key~="") || isscalar(unique(lower(ref.chem.name(entries)))));
end

function isEqual=hasEqualReactions(ref,ids,reason)
%Whether the reactions differ only in entries for the same compound
[~,reactions]=ismember(ids,ref.rxn.id);
isEqual=contains(reason,"MNXref reactions match");
texts=strings(numel(reactions),1);
for i=1:numel(reactions)*isEqual
    r=ref.rxn.first(reactions(i)):ref.rxn.first(reactions(i)+1)-1;
    key=structureKey(ref,ref.rxn.met(r));
    noKey=key=="";
    key(noKey)=lower(ref.chem.name(ref.rxn.met(r(noKey))));
    texts(i)=strjoin(sort(key),"|");
end
isEqual=isEqual && isscalar(unique(texts));
end

function key=structureKey(ref,entries)
%InChIKey without the part for the protonation, empty if there is none
key=extractBefore(pad(ref.chem.inchikey(entries(:)),27),26);
key(strip(key)=="")="";
end

function text=namedEquation(ref,r,nameOf)
%The equation with the names of the entries instead of their ids
[tokens,between]=regexp(char(ref.rxn.equation(r)),'(\S+)@(\S+)','tokens','split');
tokens=vertcat(tokens{:});
text=string(between{1});
for i=1:size(tokens,1)
    name=string(tokens{i,1});
    if isKey(nameOf,tokens{i,1})
        name=string(nameOf(tokens{i,1}));
    end
    comp=replace(tokens{i,2},["MNXD1" "MNXD2"],["1" "2"]);
    text=text+name+"["+comp+"]"+between{i+1};
end
if ~contains(ref.rxn.equation(r),"@MNXD2")
    text=erase(text,"[1]");
end
text=regexprep(text,'(^|= |\+ )1 ','$1');
end
