function newModel=ravenCobraWrapper(model)
% ravenCobraWrapper  Convert between RAVEN and COBRA structures.
%
% A structure with the field 'rules' is treated as a COBRA Toolbox
% structure and converted to RAVEN; a structure without it is treated as a
% RAVEN structure and converted to COBRA. If a COBRA structure also has a
% grRules field, that field is used and rules is not parsed.
%
% Parameters
% ----------
% model : struct
%     a RAVEN or COBRA model structure.
%
% Returns
% -------
% newModel : struct
%     the model structure in the other format: COBRA for a RAVEN input and
%     RAVEN for a COBRA input.
%
% Examples
% --------
%     newModel = ravenCobraWrapper(model);
%
% Notes
% -----
% During the RAVEN -> COBRA -> RAVEN conversion cycle the following fields
% are lost: annotation, compOutside, compMiriams, rxnComps, geneComps,
% unconstrained, and the MIRIAM identifiers of a namespace without a COBRA
% field. Boundary metabolites are lost, because the COBRA
% structure has no boundary metabolites, and are removed using
% simplifyModel before the RAVEN -> COBRA conversion. The field 'rev' is
% also partially lost; during the COBRA -> RAVEN conversion it is
% reconstructed from the lower bounds (a reaction is reversible if its
% lower bound is below zero).
%
% b and csense correspond to the one or two columns of b in RAVEN: 'E' gives
% equal limits, 'G' an upper limit of Inf and 'L' a lower limit of -Inf. A
% metabolite with two different finite limits gives an error. RAVEN
% maximises the objective, so the objective coefficients change sign if
% osenseStr of the COBRA structure is 'min'. Coupling constraints (the field
% C) are not converted, which gives a warning.
%
% A COBRA structure without modelID or modelName gives the id blankID or the
% name blankName. Without metNames, the metabolite ids are used as names.
%
% During the COBRA -> RAVEN -> COBRA conversion cycle the following fields
% are lost: geneEntrezID, modelVersion, proteins.
%
% The information about mandatory RAVEN fields was taken from the
% checkModelStruct function, whereas the corresponding information about
% COBRA fields was taken from the verifyModel function.

if isfield(model,'rules')
    isRaven=false;
else
    isRaven=true;
end

ravenPath=findRAVENroot();

% Load COBRA field information
fid             = fopen(fullfile(ravenPath,'src','conversion','COBRA_structure_fields.csv')); % Taken from https://github.com/opencobra/cobratoolbox/blob/develop/src/base/io/definitions/COBRA_structure_fields.csv
fieldFile       = textscan(fid,repmat('%s',1,15),'Delimiter','\t','HeaderLines',1);
dbFields        = ~cellfun(@isempty,fieldFile{5}); % Only keep fields with database annotations that should be translated to xxxMiriams
dbFields        = dbFields & ~contains(fieldFile{1},{'metInChIString','metKEGGID','metPubChemID','rxnECNumbers'});
COBRAnamespace  = fieldFile{5}(dbFields);
COBRAnamespace  = regexprep(COBRAnamespace,';.*',''); % Only keep first suggested namespace
COBRAfields     = fieldFile{1}(dbFields);
fclose(fid);

% Load conversion between additional COBRA fields and namespaces:
fid             = fopen(fullfile(ravenPath,'src','conversion','cobraNamespaces.csv'));
fieldFile       = textscan(fid,'%s %s','Delimiter',',','HeaderLines',0);
COBRAfields     = [COBRAfields; fieldFile{1}];
COBRAnamespace  = [COBRAnamespace; fieldFile{2}];
rxnCOBRAfields  = COBRAfields(startsWith(COBRAfields,'rxn'));
rxnNamespaces   = COBRAnamespace(startsWith(COBRAfields,'rxn'));
metCOBRAfields  = COBRAfields(startsWith(COBRAfields,'met'));
metNamespaces   = COBRAnamespace(startsWith(COBRAfields,'met'));
geneCOBRAfields = COBRAfields(startsWith(COBRAfields,'gene'));
geneNamespaces  = COBRAnamespace(startsWith(COBRAfields,'gene'));
fclose(fid);

if isRaven
    %Remove boundary metabolites
    model=simplifyModel(model);
end

% Keep fields that have identical names and content
newModel.S=model.S;
newModel.lb=model.lb;
newModel.ub=model.ub;
if isfield(model,'c')
    newModel.c=model.c;
else
    newModel.c=zeros(numel(model.rxns),1);
end
newModel.rxns=model.rxns;
optFields = {'rxnNames','rxnNotes','rxnConfidenceScores','rxnDeltaG',...
    'rxnGeneMat','rev','subSystems','comps','compNames','metCharges',...
    'metDeltaG','metFormulas','metNotes','metSmiles','genes','proteins'};
for i=1:length(optFields)
    if isfield(model,optFields{i})
        newModel.(optFields{i})=model.(optFields{i});
    end
end
    
% Convert unique fields
if isRaven
    fprintf('Converting RAVEN structure to COBRA..\n');
    %Convert from RAVEN to COBRA structure
    
    %Mandatory COBRA fields
    newModel.rxns=model.rxns;
    if all(~cellfun(@isempty,regexp(model.mets,'\[[^\]]+\]$')))
        newModel.mets=model.mets;
    else
        %Check if model has compartment info as "met_c" suffix in all metabolites:
        BiGGformat = false(size(model.mets));
        for i=1:numel(model.comps)
            compPos=model.metComps==i;
            BiGGformat(compPos)=endsWith(model.mets(compPos),['_' model.comps{i}]);
        end
        if all(BiGGformat)
            newModel.mets=model.mets;
            for i=1:numel(model.comps)
                newModel.mets=regexprep(newModel.mets,['_' regexptranslate('escape',model.comps{i}) '$'],['[' model.comps{i} ']']);
            end
        else
            newModel.mets=strcat(model.mets,'[',model.comps(model.metComps),']');
        end
    end

    %b, csense, osenseStr, genes, rules are also mandatory, but defined
    %later to match the order of fields
    
    %Optional COBRA fields
    if isfield(model,'id')
        newModel.modelID=model.id;
    end
    if isfield(model,'name')
        newModel.modelName=model.name;
    end
    if isfield(model,'eccodes')
        newModel.rxnECNumbers=model.eccodes;
    end
    if isfield(model,'rxnMiriams')
        [miriams,extractedMiriamNames]=extractMiriam(model.rxnMiriams);
        for i = 1:length(rxnCOBRAfields)
            j=ismember(extractedMiriamNames,rxnNamespaces{i});
            if any(j)
                newModel.(rxnCOBRAfields{i}) = miriams(:,j);
            end
        end
    end
    if isfield(model,'rxnReferences') % Concatenate model.rxnReferences to those extracted from model.rxnMiriams
        if isfield(newModel,'rxnReferences')
            newModel.rxnReferences = strcat(newModel.rxnReferences,{'; '},model.rxnReferences);
            newModel.rxnReferences = regexprep(newModel.rxnReferences,'^; |; $','');
        else
            newModel.rxnReferences = model.rxnReferences;
        end
    end
    if isfield(model,'metNames')
        if isfield(model,'compNames')
            compNames=model.compNames(:);
        else
            compNames=model.comps(:);
        end
        newModel.metNames=strcat(model.metNames,' [',compNames(model.metComps),']');
    end
    if isfield(model,'metMiriams')
        [miriams,extractedMiriamNames]=extractMiriam(model.metMiriams);
        %Shorten miriam names for KEGG and PubChem. These shorter names
        %will be used later to concatenate KEGG COMPOUND/GLYCAN and PubChem
        %Compound/Substance, into corresponding COBRA model fields
        extractedMiriamNames=regexprep(extractedMiriamNames,'^kegg\..+','kegg');
        extractedMiriamNames=regexprep(extractedMiriamNames,'^pubchem\..+','pubchem');
        i=ismember(extractedMiriamNames,'kegg');
        if any(i) % Combine KEGG compounds and glycans
            for j=1:length(i)
                if i(j) && isfield(newModel,'metKEGGID')~=1
                    newModel.metKEGGID=miriams(:,j);
                elseif i(j)
                    newModel.metKEGGID=strcat(newModel.metKEGGID,';',miriams(:,j));
                end
            end
            newModel.metKEGGID=regexprep(newModel.metKEGGID,'^;|;$','');
        end
        i=ismember(extractedMiriamNames,'pubchem');
        if any(i) % Combine Pubchem compounds and substances
            for j=1:length(i)
                if i(j) && isfield(newModel,'metPubChemID')~=1
                    newModel.metPubChemID=miriams(:,j);
                elseif i(j)
                    newModel.metPubChemID=strcat(newModel.metPubChemID,';',miriams(:,j));
                end
            end
            newModel.metPubChemID=regexprep(newModel.metPubChemID,'^;|;$','');
        end
        %All other Miriams can be directly parsed with no modifications:
        for i = 1:length(metCOBRAfields)
            j=ismember(extractedMiriamNames,metNamespaces{i});
            if any(j)
                newModel.(metCOBRAfields{i}) = miriams(:,j);
            end
        end
    end
    if isfield(model,'inchis')
        newModel.metInChIString=regexprep(strcat('InChI=', regexprep(model.inchis,'^InChI=','')),'^InChI=$','');
    end
    [newModel.b,newModel.csense]=limitsToCsense(model.b);
    newModel.osenseStr='max';
    if isfield(model,'geneMiriams')
        [miriams,extractedMiriamNames]=extractMiriam(model.geneMiriams);
        for i = 1:length(geneCOBRAfields)
            j=ismember(extractedMiriamNames,geneNamespaces{i});
            if any(j)
                newModel.(geneCOBRAfields{i}) = miriams(:,j);
            end
        end
    end
    if isfield(model,'geneShortNames')
        newModel.geneNames=model.geneShortNames;
    end
    if isfield(model,'genes')
        newModel.rules=grrulesToRules(model);
    else
        fprintf('WARNING: no genes detected. The model therefore may not be exportable to SBML file with writeCbModel\n');
    end
    % If needed, normalise subSystems to cell-of-cells format
    if isfield(newModel,'subSystems') && ~isempty(newModel.subSystems)
        if ~iscell(newModel.subSystems{1})
            newModel.subSystems = cellfun(@(x) {x}, newModel.subSystems, 'UniformOutput', false);
        end
    end
else
    fprintf('Converting COBRA structure to RAVEN..\n');
    %Convert from COBRA to RAVEN structure

    %Mandatory RAVEN fields
    newModel.mets=model.mets;
    if ~isfield(model,'comps')
        %Since 'comps' field is not mandatory in COBRA, it may be required
        %to obtain the non-redundant list of comps from metabolite ids, if
        %'comps' field is not available
        newModel.comps = unique(regexprep(model.mets,'.*\[([^\]]+)\]$','$1'));
    end
    if ~isfield(newModel,'compNames')
        newModel.compNames = newModel.comps;
    end
    compSuffixes=[newModel.comps(:);newModel.compNames(:)];
    compSuffixes=strcat({'\['},regexptranslate('escape',compSuffixes(~cellfun(@isempty,compSuffixes))),{'\]$'});
    for i=1:numel(compSuffixes)
        newModel.mets=regexprep(newModel.mets,compSuffixes{i},'');
    end
    
    %In some cases (e.g. any model that uses BiGG ids as main ids), there
    %may be overlapping mets due to removal of compartment info. To avoid
    %this, we change compartments from e.g. [c] into _c
    if numel(unique(newModel.mets))~=numel(model.mets)
        newModel.mets=model.mets;
        for i=1:numel(newModel.comps)
            newModel.mets=regexprep(newModel.mets,['\[' regexptranslate('escape',newModel.comps{i}) '\]$'],['_' newModel.comps{i}]);
        end
    end
    %Since COBRA no longer contains rev field it is assumed that rxn is
    %reversible if its lower bound is set below zero
    if ~isfield(model,'rev')
        newModel.rev=double(model.lb(:)<0);
    end
    newModel.b=csenseToLimits(model);
    if isfield(model,'osenseStr') && strncmpi(model.osenseStr,'min',3)
        newModel.c=0-newModel.c; %keeps 0, where -0 would differ in a file
    end
    if isfield(model,'C') && ~isempty(model.C)
        warning('RAVEN:lostFields','The coupling constraints (field C) are not converted to the RAVEN structure.')
    end
   
    %metComps is also mandatory, but defined later to match the order of
    %fields
    
    newModel.id='blankID';
    if isfield(model,'modelID') && ~isempty(model.modelID)
        newModel.id=model.modelID;
    end
    newModel.name='blankName';
    if isfield(model,'modelName') && ~isempty(model.modelName)
        newModel.name=model.modelName;
    end

    %Optional RAVEN fields
    if isfield(model,'rules') && ~isfield(model,'grRules')
        model.grRules        = rulesTogrrules(model);
    end
    if isfield(model,'grRules')
        [grRules,rxnGeneMat] = standardizeGrRules(model,true);
        newModel.grRules     = grRules;
        newModel.rxnGeneMat  = rxnGeneMat;
    end
    if isfield(model,'rxnECNumbers')
        newModel.eccodes=regexprep(model.rxnECNumbers,'EC[:\s]*','');
    end
    if any(isfield(model,rxnCOBRAfields))
        fields=rxnCOBRAfields(2:end); %The first is rxnReferences
        ids=[];
        if isfield(model,'rxnReferences')
            %PubMed ids go to rxnMiriams, other references stay in rxnReferences
            references=splitIds(model.rxnReferences,'; ','');
            isPubmed=~cellfun(@isempty,regexp(references.value,'^\d+$','once'));
            ids.owner=references.owner(isPubmed);
            ids.value=references.value(isPubmed);
            ids.name=repmat(rxnNamespaces(1),sum(isPubmed),1);
            if ~all(isPubmed)
                newModel.rxnReferences=repmat({''},numel(model.rxns),1);
                owner=references.owner(~isPubmed);
                text=references.value(~isPubmed);
                for i=unique(owner)'
                    newModel.rxnReferences{i}=strjoin(text(owner==i),'; ');
                end
            end
        end
        newModel.rxnMiriams=collectMiriams(model,fields,rxnNamespaces(2:end),numel(model.rxns),ids);
    end
    if any(isfield(model,geneCOBRAfields))
        newModel.geneMiriams=collectMiriams(model,geneCOBRAfields,geneNamespaces,numel(model.genes),[]);
    end
    if isfield(model,'geneNames')
        newModel.geneShortNames=model.geneNames;
    end
    if isfield(model,'metNames')
        newModel.metNames=model.metNames;
        for i=1:numel(compSuffixes)
            newModel.metNames=regexprep(newModel.metNames,compSuffixes{i},'');
        end
        newModel.metNames=deblank(newModel.metNames);
    else
        newModel.metNames=newModel.mets;
    end
    newModel.metComps=regexprep(model.mets,'^.+\[','');
    newModel.metComps=regexprep(newModel.metComps,'\]$','');
    [~, newModel.metComps]=ismember(newModel.metComps,newModel.comps);
    if isfield(model,'metInChIString')
        newModel.inchis=regexprep(model.metInChIString,'^InChI=','');
    end
    printWarning=false;
    if any(isfield(model,[metCOBRAfields;'metKEGGID';'metPubChemID']))
        ids=struct('owner',zeros(0,1),'value',{cell(0,1)},'name',{cell(0,1)});
        if isfield(model,'metKEGGID')
            kegg=splitIds(model.metKEGGID,';','kegg.compound');
            isGlycan=startsWith(kegg.value,'G');
            kegg.name(isGlycan)={'kegg.glycan'};
            isUsed=isGlycan | startsWith(kegg.value,'C');
            ids=structfun(@(x) x(isUsed),kegg,'UniformOutput',false);
        end
        if isfield(model,'metPubChemID')
            pubchem=splitIds(model.metPubChemID,';','pubchem.compound');
            isSubstance=startsWith(pubchem.value,'SID:');
            pubchem.name(isSubstance)={'pubchem.substance'};
            printWarning=~all(isSubstance | startsWith(pubchem.value,'CID:'));
            ids=appendIds(ids,pubchem);
        end
        newModel.metMiriams=collectMiriams(model,metCOBRAfields,metNamespaces,numel(model.mets),ids);
    end
    % Flatten subSystems if every reaction has exactly one subsystem.
    if isfield(newModel,'subSystems') && ~isempty(newModel.subSystems)
        if all(cellfun(@(x) iscell(x) && isscalar(x), newModel.subSystems))
            newModel.subSystems = transpose([newModel.subSystems{:}]);
        end
    end
    if printWarning
        fprintf('Could not determine whether PubChemIDs are compounds (CID)\n or substances (SID). All annotated PubChemIDs will therefore \n be assigned as compounds (CID).\n');
    end
end

% Order fields
newModel=standardizeModelFieldOrder(newModel); % Corrects for both RAVEN and COBRA models
end

function rules=grrulesToRules(model)
%Changes all gene names in grRules to 'x(geneNumber)' and changes 'or' and
%'and' relations to the corresponding symbols
if ~isfield(model,'grRules')
    rules=repmat({''},numel(model.rxns),1);
    return
end
geneNumbers=arrayfun(@(i) sprintf('x(%d)',i),(1:numel(model.genes))','UniformOutput',false);
operators={'and';'AND';'or';'OR'};
rules=mapRuleGenes(model.grRules,[model.genes(:);operators],[geneNumbers;{'&';'&';'|';'|'}]);
rules=strtrim(rules);
end

function grRules=rulesTogrrules(model)
%Replaces x(i) by the gene IDs and &/| by and/or, and removes redundant
%parentheses
grRules=repmat({''},size(model.rules));
hasRule=~cellfun(@isempty,model.rules);
[uniqueRules,~,ruleIndex]=unique(model.rules(hasRule));
for i=1:numel(uniqueRules)
    [geneNumbers,between]=regexp(uniqueRules{i},'x\((\d+)\)','tokens','split');
    between=regexprep(regexprep(between,'\s*&+\s*',' and '),'\s*\|+\s*',' or ');
    genes=cellfun(@(x) model.genes{str2double(x{1})},geneNumbers,'UniformOutput',false);
    parts=[between;[genes,{''}]];
    rule=[parts{:}];
    try
        rule=grRuleToString(parseGrRule(rule));
    catch err
        %A rule that cannot be parsed is kept as it is
        if ~strcmp(err.identifier,'RAVEN:badGrRule')
            rethrow(err)
        end
    end
    uniqueRules{i}=rule;
end
grRules(hasRule)=uniqueRules(ruleIndex);
end

function [b,csense]=limitsToCsense(limits)
%b and csense from the lower and upper limits in the columns of b in RAVEN
%A row with the limits -Inf and Inf becomes 'L' with b=Inf
lower=full(limits(:,1));
upper=full(limits(:,min(2,size(limits,2))));
isRange=lower~=upper & ~isinf(lower) & ~isinf(upper);
if any(isRange)
    error('RAVEN:badInput','%s',['A COBRA structure cannot hold metabolites with two '...
        'different finite limits in b: rows ' num2str(find(isRange)') '.'])
end
b=lower;
csense=repmat('E',numel(lower),1);
csense(lower~=upper)='G';
isUpper=lower~=upper & isinf(lower);
csense(isUpper)='L';
b(isUpper)=upper(isUpper);
end

function limits=csenseToLimits(model)
%The columns of b in RAVEN from b and csense: one if all are equalities
limits=zeros(numel(model.mets),1);
if isfield(model,'b')
    limits=full(model.b(:));
end
if isfield(model,'csense') && any(model.csense(:)~='E')
    limits=[limits limits];
    limits(model.csense(:)=='G',2)=Inf;
    limits(model.csense(:)=='L',1)=-Inf;
end
end

function ids=splitIds(values,separator,namespace)
%The identifiers in a COBRA field with several per element: the index of the element
%(owner), the identifier (value) and the namespace (name) of each
values=values(:);
owner=find(~cellfun(@isempty,values));
parts=cellfun(@(x) reshape(strsplit(x,separator),[],1),values(owner),'UniformOutput',false);
ids.owner=reshape(repelem(owner,cellfun(@numel,parts)),[],1);
ids.value=strtrim(vertcat(cell(0,1),parts{:}));
isUsed=~cellfun(@isempty,ids.value);
ids.owner=ids.owner(isUsed);
ids.value=ids.value(isUsed);
ids.name=repmat({namespace},numel(ids.value),1);
end

function ids=appendIds(ids,newIds)
ids.owner=[ids.owner;newIds.owner];
ids.value=[ids.value;newIds.value];
ids.name=[ids.name;newIds.name];
end

function miriams=collectMiriams(model,fields,namespaces,n,ids)
%The MIRIAM structures of n entities from COBRA annotation fields. ids holds identifiers
%that are placed before those of the fields
if isempty(ids)
    ids=struct('owner',zeros(0,1),'value',{cell(0,1)},'name',{cell(0,1)});
end
for i=1:numel(fields)
    if isfield(model,fields{i})
        ids=appendIds(ids,splitIds(model.(fields{i}),';',namespaces{i}));
    end
end
miriams=cell(n,1);
if isempty(ids.owner)
    return
end
[owner,order]=sort(ids.owner);
first=find([true;diff(owner)~=0]);
last=[first(2:end)-1;numel(owner)];
for i=1:numel(first)
    entries=order(first(i):last(i));
    miriams{owner(first(i))}=struct('name',{ids.name(entries)},'value',{ids.value(entries)});
end
end
