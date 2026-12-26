function [compounds,rxns]=collectMNXinput(model,ref)
% collectMNXinput  Gather what a model states about its metabolites and reactions.
%
% Metabolites with the same name in different compartments are one compound,
% with the formulas, charges and annotations of all of them. If the metabolite
% ids of the model are those of BiGG, SEED, MetaCyc or KEGG, they count as
% annotations of the metabolites that have none for this database.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% ref : struct
%     the reference of loadMNXref.
%
% Returns
% -------
% compounds : struct
%     one element per field and compound: name, formula, charge, xref and
%     inchikey as decideMNXids uses them, and ofMet, the index of the compound
%     per metabolite of the model.
% rxns : struct
%     the participants as rxn, compound, comp and coef, one element each, and
%     per reaction id, ec, subSystems, compared and skipped, the reason why a
%     reaction is not compared.

nM=numel(model.mets);
nR=numel(model.rxns);
ids=string(model.mets(:));
names=strings(nM,1);
if isfield(model,'metNames')
    names=strip(string(model.metNames(:)));
end
names(ismissing(names))="";
names=regexprep(names,"[\t\r\n]+"," "); %the decision file has one line per name
comps=string(model.comps(:));
comps=unique([comps;regexprep(comps,"^C_","")]); %compartment 'C_c' and metabolite 'atp_c'
comps=string(regexptranslate('escape',cellstr(comps)));
suffix="("+strjoin(["\[("+strjoin(comps,"|")+")\]" "_("+strjoin(comps,"|")+")"],"|")+")$";
names=regexprep(names,"\s*\[("+strjoin(comps,"|")+")\]$","");
base=regexprep(ids,suffix,"");
isSuffixed=~cellfun(@isempty,regexp(cellstr(names),"[-_]("+strjoin(comps,"|")+")$",'once'));
if mean(isSuffixed)>0.9
    names=regexprep(names,"[-_]("+strjoin(comps,"|")+")$","");
end
names(names=="")=base(names=="");

%Names that occur twice in a compartment stand for different compounds
[~,~,name]=unique(names);
[~,~,place]=unique([name model.metComps(:)],'rows');
count=accumarray(place,1);
isRepeated=accumarray(name,count(place),[],@max)>1;
key=names;
key(isRepeated(name))=names(isRepeated(name))+char(9)+base(isRepeated(name));
[~,first,ofMet]=unique(key,'stable');
nC=numel(first);
compounds.name=names(first);
compounds.label=compounds.name; %unique, with the id if the name is not
isRepeated=isRepeated(name(first));
compounds.label(isRepeated)=compounds.name(isRepeated)+" ("+base(first(isRepeated))+")";
compounds.ofMet=ofMet;

formula=strings(nM,1);
if isfield(model,'metFormulas')
    formula=string(model.metFormulas(:));
end
formula(ismissing(formula))="";
compounds.formula=groupValues(formula(formula~=""),ofMet(formula~=""),nC);
charge=nan(nM,1);
if isfield(model,'metCharges')
    charge=double(model.metCharges(:));
end
if all(charge==0 | isnan(charge))
    charge(:)=NaN; %not even H+ has a charge: the model does not state them
end
compounds.charge=groupValues(charge(~isnan(charge)),ofMet(~isnan(charge)),nC);

%Database identifiers and structures
[row,source,value]=listMiriams(model,'metMiriams');
source=lower(source);
isStructure=ismember(source,["inchikey" "inchi_key" "inchi"]);
structures=value(isStructure);
structureRow=row(isStructure);
isInChI=startsWith(structures,"InChI=");
for field=["inchis" "metInChIKeys"]
    if isfield(model,field)
        text=string(model.(field)(:));
        text(ismissing(text))="";
        structures=[structures;text(text~="")]; %#ok<AGROW>
        structureRow=[structureRow;find(text~="")]; %#ok<AGROW>
        isInChI=[isInChI;startsWith(text(text~=""),["InChI=" "1S/" "1/"])]; %#ok<AGROW>
    end
end
structures(isInChI)=inchiToKey(structures(isInChI));
isKey=~cellfun(@isempty,regexp(cellstr(structures),'^[A-Z]{14}-[A-Z]{10}-[A-Z]$','once'));
compounds.inchikey=groupValues(structures(isKey),ofMet(structureRow(isKey)),nC);

prefixes=["chebi" "chebi";"kegg.compound" "kegg";"kegg.glycan" "kegg";"kegg.drug" "kegg"; ...
    "bigg.metabolite" "bigg.metabolite";"hmdb" "hmdb";"lipidmaps" "lipidmaps"; ...
    "metacyc.compound" "metacyc.compound";"biocyc" "metacyc.compound";"seed.compound" "seed.compound"];
[isUsed,position]=ismember(source,prefixes(:,1));
[row,value,prefix]=deal(row(isUsed),value(isUsed),prefixes(position(isUsed),2));
parts=regexp(cellstr(value),'\s*;\s*','split');
n=cellfun(@numel,parts);
row=repeatRows(row,n);
prefix=repeatRows(prefix(:),n);
value=string([parts{:}]');
value=regexprep(value,"^(CHEBI:|META:)","","ignorecase");
isKEGG=prefix=="kegg";
kegg=["C" "kegg.compound";"G" "kegg.glycan";"D" "kegg.drug"];
[isKnown,position]=ismember(extractBefore(pad(value,1),2),kegg(:,1));
prefix(isKEGG & isKnown)=kegg(position(isKEGG & isKnown),2);
isHMDB=prefix=="hmdb";
number=regexprep(value(isHMDB),"^HMDB0*","");
value(isHMDB)="HMDB"+pad(number,7,'left','0');
keep=value~="";
[row,prefix,value]=deal(row(keep),prefix(keep),value(keep));
[prefixOfIds,idValue]=databaseOfIds(base,ref);
isMissing=prefixOfIds~="" & ~ismember(ofMet+" "+prefixOfIds,ofMet(row)+" "+prefix);
xref=[prefix+":"+value;prefixOfIds(isMissing)+":"+idValue(isMissing)];
compounds.xref=groupValues(xref,ofMet([row;find(isMissing)]),nC);

%Reactions
[met,rxns.rxn,rxns.coef]=find(model.S);
[met,rxns.rxn,rxns.coef]=deal(met(:),rxns.rxn(:),rxns.coef(:));
rxns.compound=ofMet(met);
rxns.comp=double(reshape(model.metComps(met),[],1));
label=string(model.rxns(:));
if isfield(model,'rxnNames')
    label=label+" "+string(model.rxnNames(:));
end
rxns.id=string(model.rxns(:));
rxns.skipped=strings(nR,1);
rxns.skipped(contains(label,["biomass" "pseudoreaction" "slime"],'IgnoreCase',true))="pseudoreaction";
rxns.skipped(accumarray(rxns.rxn,1,[nR 1])<=1)="exchange";
rxns.compared=rxns.skipped=="";
text=strings(nR,1);
if isfield(model,'eccodes')
    text=string(cellfun(@(x) strjoin(cellstr(x),';'),model.eccodes(:),'UniformOutput',false));
end
[row,source,value]=listMiriams(model,'rxnMiriams');
isEC=source=="ec-code";
numbers=[regexp(cellstr(text),'\d+\.\d+\.\d+\.\d+','match');regexp(cellstr(value(isEC)),'\d+\.\d+\.\d+\.\d+','match')];
row=repeatRows([(1:nR)';row(isEC)],cellfun(@numel,numbers));
rxns.ec=groupValues(string([numbers{:}]'),row,nR);
rxns.subSystems=repmat({strings(0,1)},nR,1);
if isfield(model,'subSystems')
    rxns.subSystems=cellfun(@(x) reshape(split(strjoin(string(x),";"),";"),[],1),model.subSystems(:),'UniformOutput',false);
    rxns.subSystems=cellfun(@(x) x(~ismissing(x) & x~=""),rxns.subSystems,'UniformOutput',false);
end
end

function [prefix,ids]=databaseOfIds(ids,ref)
%The database from which the metabolite ids of the model are, if at least half
%of them are in it. prefix is "" for the other ids
ids=regexprep(ids,"^M_","");
[code,text]=regexp(ids,"__(\d+)__",'tokens','split','forceCellOutput');
for i=find(~cellfun(@isempty,code))'
    ids(i)=strjoin(text{i},string(char(str2double([code{i}{:}])')));
end
kegg=["C" "kegg.compound";"G" "kegg.glycan";"D" "kegg.drug"];
[isKnown,type]=ismember(extractBefore(pad(ids,1),2),kegg(:,1));
prefixes=[repmat(["bigg.metabolite" "seed.compound" "metacyc.compound"],numel(ids),1) repmat("",numel(ids),1)];
prefixes(isKnown,4)=kegg(type(isKnown),2);
isFound=ismember(prefixes+":"+ids,ref.chemXref.key);
[~,first]=unique(ids);
[share,database]=max(mean(isFound(first,:),1));
prefix=strings(numel(ids),1);
if share>=0.5
    prefix(isFound(:,database))=prefixes(isFound(:,database),database);
end
end

function values=groupValues(value,group,n)
%The different values per group, as column vectors in a cell array
[pairs,first]=unique([group(:) findgroups(value(:))],'rows');
value=reshape(value(first),[],1);
values=mat2cell(value,accumarray(pairs(:,1),1,[n 1]),1);
end

function [row,source,value]=listMiriams(model,field)
%All annotations of a MIRIAM field as one list
row=zeros(0,1);
source=strings(0,1);
value=strings(0,1);
if ~isfield(model,field)
    return
end
miriams=model.(field)(:);
hasMiriam=find(~cellfun(@isempty,miriams));
names=cellfun(@(x) reshape(string(x.name),[],1),miriams(hasMiriam),'UniformOutput',false);
values=cellfun(@(x) reshape(string(x.value),[],1),miriams(hasMiriam),'UniformOutput',false);
row=repeatRows(hasMiriam,cellfun(@numel,names));
source=vertcat(source,names{:});
value=strip(vertcat(value,values{:}));
end
