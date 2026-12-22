function writeYAMLmodel(model,varargin)
% writeYAMLmodel  Write a model to a YAML file in the cobra-format !!omap structure.
%
% The format uses the standard !!omap layout, extended with RAVEN-only
% top-level per-entry keys (inchis, deltaG, metFrom, rxnFrom, references,
% confidence_score, protein, notes) and the GECKO ec-rxns and ec-enzymes
% sections.
% Reaction EC numbers are written inside the `annotation` block as
% `ec-code`, not as a top-level reaction key.
%
% A compartment without a name is written with its id as name. The format has
% no key for b, unconstrained, compOutside, the compartments of reactions and
% genes, and some less used fields: a warning names those that are not empty.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% fileName : char
%     name of the file. A dialog window opens if no file name is specified.
% sortIds : logical
%     true to sort metabolites, reactions, genes and compartments
%     alphabetically by their identifier. If false, they keep their original
%     order (default false).
%
% Examples
% --------
%     writeYAMLmodel(model,fileName,sortIds);
p=parseRAVENargs(varargin, {'fileName',[]; 'sortIds',false});
fileName=p.fileName; sortIds=p.sortIds;
if isempty(fileName)
    [fileName, pathName] = uiputfile({'*.yml;*.yaml'}, 'Select file for model export',[model.id '.yml']);
    if fileName == 0
        error('You should provide a file location')
    else
        fileName = fullfile(pathName,fileName);
    end
end
fileName=char(fileName);
if ~endsWith(fileName,{'.yml','.yaml'})
    fileName = strcat(fileName,'.yml');
end

%Check that model is in RAVEN format:
if isfield(model,'rules')
    model = ravenCobraWrapper(model);
end

%Check that the model structure has no problems
checkModelStruct(model);
warnLostFields(model,'YAML',{'rxns','lb','ub','c','grRules','rxnNames','eccodes',...
    'subSystems','rxnFrom','rxnNotes','rxnReferences','rxnConfidenceScores',...
    'rxnDeltaG','rxnMiriams','mets','metComps','metNames','metFormulas','inchis',...
    'metSmiles','metNotes','metFrom','metCharges','metDeltaG','metMiriams','genes',...
    'geneShortNames','proteins','geneMiriams','comps','compNames','compMiriams'});

%Sort identifiers alphabetically
if sortIds == true
    model = sortIdentifiers(model);
end

%The text is built completely before the file is opened. Each part has one row per
%entity and one column per key, in the order of the keys in the file.
nMets=numel(model.mets);
mets=[repmat({['  - !!omap' newline]},nMets,1), ...
    textLines(model,'mets','    - id',nMets), ...
    textLines(model,'metNames','    - name',nMets), ...
    keyLines('    - compartment',yamlText(model.comps(model.metComps))), ...
    numberLines(model,'metCharges','    - charge',nMets), ...
    textLines(model,'metFormulas','    - formula',nMets), ...
    annotationLines(model,'metMiriams','metSmiles','smiles','    ',nMets), ...
    textLines(model,'inchis','    - inchis',nMets), ...
    numberLines(model,'metDeltaG','    - deltaG',nMets), ...
    textLines(model,'metFrom','    - metFrom',nMets), ...
    textLines(model,'metNotes','    - notes',nMets)];

nRxns=numel(model.rxns);
%Only non-zero objective coefficients are written
model.c=full(double(model.c(:)));
model.c(model.c==0)=NaN;
%The keys of the reactions follow the order of cobrapy, then the keys that only RAVEN has
rxns=[repmat({['  - !!omap' newline]},nRxns,1), ...
    textLines(model,'rxns','    - id',nRxns), ...
    textLines(model,'rxnNames','    - name',nRxns), ...
    coefficientLines(model.S,model.mets,'    - metabolites'), ...
    numberLines(model,'lb','    - lower_bound',nRxns), ...
    numberLines(model,'ub','    - upper_bound',nRxns), ...
    textLines(model,'grRules','    - gene_reaction_rule',nRxns), ...
    numberLines(model,'c','    - objective_coefficient',nRxns), ...
    subsystemLines(model,nRxns), ...
    annotationLines(model,'rxnMiriams','eccodes','ec-code','    ',nRxns), ...
    textLines(model,'rxnReferences','    - references',nRxns), ...
    textLines(model,'rxnFrom','    - rxnFrom',nRxns), ...
    numberLines(model,'rxnDeltaG','    - deltaG',nRxns), ...
    numberLines(model,'rxnConfidenceScores','    - confidence_score',nRxns), ...
    textLines(model,'rxnNotes','    - notes',nRxns)];

%A model without genes gets an explicit empty list: a bare "genes:" is null
if isfield(model,'genes') && ~isempty(model.genes)
    nGenes=numel(model.genes);
    genes=[repmat({['  - !!omap' newline]},nGenes,1), ...
        textLines(model,'genes','    - id',nGenes), ...
        textLines(model,'geneShortNames','    - name',nGenes), ...
        annotationLines(model,'geneMiriams','','','    ',nGenes), ...
        textLines(model,'proteins','    - protein',nGenes)];
    geneText=['- genes:' newline joinRows(genes)];
else
    geneText=['- genes: []' newline];
end

nComps=numel(model.comps);
compNames=model.comps(:);
if isfield(model,'compNames')
    hasName=~cellfun(@isempty,model.compNames(:));
    compNames(hasName)=model.compNames(hasName);
end
comps=[joinTexts({'  - '},model.comps(:),{': '},yamlText(compNames),{newline}), ...
    annotationLines(model,'compMiriams','','','  ',nComps)];

ecText='';
if isfield(model,'ec')
    ecText=ecSections(model.ec);
end

text=['!!omap' newline metadataText(model) ...
    '- metabolites:' newline joinRows(mets) ...
    '- reactions:' newline joinRows(rxns) ...
    geneText ...
    '- compartments: !!omap' newline joinRows(comps) ...
    ecText];

fid = fopen(fileName,'wt');
if fid == -1
    error('RAVEN:badInput','Cannot write to %s, does the directory exist?',fileName)
end
fprintf(fid,'%s',text);
fclose(fid);
end

function text=ecSections(ec)
% The gecko_light key and the ec-rxns and ec-enzymes sections of a GECKO model.
if ec.geckoLight; geckoLight='true'; else; geckoLight='false'; end
nRxns=numel(ec.rxns);
%A reaction without enzymes gets no enzymes key
enzymes=repmat({''},nRxns,1);
if isfield(ec,'rxnEnzMat') && ~isempty(ec.rxnEnzMat)
    enzymes=coefficientLines(ec.rxnEnzMat',ec.enzymes,'    - enzymes');
    enzymes(~any(ec.rxnEnzMat,2))={''};
end
rxns=[repmat({['  - !!omap' newline]},nRxns,1), ...
    textLines(ec,'rxns','    - id',nRxns), ...
    numberLines(ec,'kcat','    - kcat',nRxns), ...
    textLines(ec,'source','    - source',nRxns), ...
    textLines(ec,'notes','    - notes',nRxns), ...
    ecCodeLines(ec,nRxns), ...
    enzymes];

nEnzymes=numel(ec.genes);
proteins=[repmat({['  - !!omap' newline]},nEnzymes,1), ...
    textLines(ec,'genes','    - genes',nEnzymes), ...
    textLines(ec,'enzymes','    - enzymes',nEnzymes), ...
    numberLines(ec,'mw','    - mw',nEnzymes), ...
    textLines(ec,'sequence','    - sequence',nEnzymes), ...
    numberLines(ec,'concs','    - concs',nEnzymes)];

text=['- gecko_light: ' geckoLight newline ...
    '- ec-rxns:' newline joinRows(rxns) ...
    '- ec-enzymes:' newline joinRows(proteins)];
end

function text=joinRows(lines)
% Concatenate the elements row by row.
lines=lines.';
text=[lines{:}];
if isempty(text)
    text='';
end
end

function lines=textLines(model,field,key,n)
% One "key: value" line per entity, '' where the field is absent or empty.
lines=repmat({''},n,1);
if ~isfield(model,field)
    return
end
values=model.(field)(:);
hasValue=find(~cellfun(@isempty,values));
if ~isempty(hasValue)
    lines(hasValue)=keyLines(key,yamlText(values(hasValue)));
end
end

function lines=numberLines(model,field,key,n)
% One "key: number" line per entity, '' where the field is absent or NaN.
lines=repmat({''},n,1);
if ~isfield(model,field)
    return
end
values=model.(field)(:);
hasValue=find(~isnan(values));
if ~isempty(hasValue)
    lines(hasValue)=keyLines(key,formatNumbers(values(hasValue)));
end
end

function texts=joinTexts(varargin)
% Join cell arrays of text element by element, where a cell with one element is used for all.
if any(cellfun(@isempty,varargin))
    texts=cell(0,1);
else
    texts=strcat(varargin{:});
end
end

function lines=keyLines(key,values)
lines=joinTexts({[key ': ']},values(:),{newline});
end

function lines=coefficientLines(S,ids,key)
% A map of ids and coefficients per column of S, sorted by id.
lines=repmat({[key ': !!omap []' newline]},size(S,2),1);
[row,column,values]=find(S);
row=row(:); column=column(:); values=full(values(:));
hasValue=~isnan(values);
row=row(hasValue); column=column(hasValue); values=values(hasValue);
if isempty(row)
    return
end
[~,order]=sort(ids(:));
rank(order,1)=(1:numel(ids))';
[~,order]=sortrows([column rank(row)]);
entries=joinTexts({'      - '},reshape(ids(row(order)),[],1),{': '},formatNumbers(values(order)),{newline});
lines=blockLines(lines,column(order),[key ': !!omap' newline],entries);
end

function blocks=blockLines(blocks,owner,header,entries)
% Set blocks{owner} to the header and the lines of that owner. The owners are sorted.
first=find([true;diff(owner)~=0]);
last=[first(2:end)-1;numel(owner)];
for i=1:numel(first)
    blocks{owner(first(i))}=[header entries{first(i):last(i)}];
end
end

function lines=subsystemLines(model,n)
% The subsystems of a reaction are always a list.
lines=repmat({''},n,1);
if ~isfield(model,'subSystems')
    return
end
subSystems=model.subSystems;
if ~iscell(subSystems)
    subSystems=cellstr(subSystems);
end
subSystems=subSystems(:);
isText=~cellfun(@iscell,subSystems);
subSystems(isText)=cellfun(@(x) {x},subSystems(isText),'UniformOutput',false);
subSystems=cellfun(@(x) reshape(x,[],1),subSystems,'UniformOutput',false);
owner=reshape(repelem((1:numel(subSystems))',cellfun(@numel,subSystems)),[],1);
names=vertcat(cell(0,1),subSystems{:});
hasName=~cellfun(@isempty,names);
lines=listLines(lines,owner(hasName),{'subsystem'},true,names(hasName),'    ');
end

function lines=ecCodeLines(ec,n)
% The EC numbers of an ec-rxns entry: a list if there are several.
lines=repmat({''},n,1);
if ~isfield(ec,'eccodes')
    return
end
[codes,owner]=splitIds(ec.eccodes(:));
lines=listLines(lines,owner,{'eccodes'},false,codes,'    ');
end

function lines=annotationLines(model,miriamField,extraField,extraKey,indent,n)
% The annotation block of each entity: its MIRIAM identifiers, and the codes of an extra
% field that is always a list, in the alphabetical order of the keys. The keys are
% indented by six spaces, which readYAMLmodel needs for compartments.
lines=repmat({''},n,1);
ids=cell(0,1); owner=zeros(0,1); keys=cell(0,1);
if isfield(model,miriamField)
    [miriams,names]=extractMiriam(model.(miriamField));
    [ids,position]=splitIds(miriams(:));
    [owner,column]=ind2sub(size(miriams),position);
    keys=reshape(names(column),[],1);
end
isExtra=false(numel(ids),1);
if ~isempty(extraField) && isfield(model,extraField)
    [extraIds,extraOwner]=splitIds(model.(extraField)(:));
    ids=[ids;extraIds];
    owner=[owner;extraOwner];
    keys=[keys;repmat({extraKey},numel(extraIds),1)];
    isExtra=[isExtra;true(numel(extraIds),1)];
end
lines=listLines(lines,owner,keys,isExtra,ids,'      ');
hasLines=~cellfun(@isempty,lines);
if any(hasLines)
    lines(hasLines)=joinTexts({[indent '- annotation: !!omap' newline]},lines(hasLines));
end
end

function [ids,owner]=splitIds(values)
% The identifiers of values with several identifiers separated by ";", and the position in
% values of each.
ids=cell(0,1);
owner=zeros(0,1);
hasValue=find(~cellfun(@isempty,values));
if isempty(hasValue)
    return
end
parts=regexp(strrep(values(hasValue),' ',''),';','split');
owner=reshape(repelem(hasValue(:),cellfun(@numel,parts(:))),[],1);
ids=[parts{:}];
ids=strtrim(ids(:));
hasId=~cellfun(@isempty,ids);
ids=ids(hasId);
owner=owner(hasId);
end

function lines=listLines(lines,owner,keys,isList,values,pad)
% Per owner and key "- key: value" for one value, or "- key:" with a list for several
% values and for the keys with isList true. The keys of an owner are in alphabetical order.
if isempty(values)
    return
end
if isscalar(keys); keys=repmat(keys,numel(values),1); end
if isscalar(isList); isList=repmat(isList,numel(values),1); end
[keyNames,~,keyIndex]=unique(keys);
[~,order]=sortrows([owner keyIndex(:) isList]);
[~,~,group]=unique([owner(order) keyIndex(order) isList(order)],'rows');
isFirst=[true;diff(group)~=0];
nValues=accumarray(group,1);
isList=isList(order) | nValues(group)>1;
keys=reshape(keyNames(keyIndex(order)),[],1);
values=yamlText(values(order));

entries=cell(numel(values),1);
isScalarKey=~isList;
if any(isScalarKey)
    entries(isScalarKey)=joinTexts({[pad '- ']},keys(isScalarKey),{': '},values(isScalarKey),{newline});
end
if any(isList)
    entries(isList)=joinTexts({[pad '  - ']},values(isList),{newline});
    isHead=isList & isFirst;
    entries(isHead)=joinTexts({[pad '- ']},keys(isHead),{[':' newline]},entries(isHead));
end
lines=blockLines(lines,owner(order),'',entries);
end

function text=metadataText(model)
% The metaData block. The date of the model is kept; a model without a date gets today's.
text=['- metaData: !!omap' newline ...
    metaLine('id',valueOrDefault(model,'id','blankID')) ...
    metaLine('name',valueOrDefault(model,'name','blankName'))];
if isfield(model,'description') && ~isempty(model.description)
    text=[text metaLine('full_name',model.description)];
end
if isfield(model,'version') && ~isempty(model.version)
    text=[text metaLine('version',model.version)];
end
text=[text metaLine('date',valueOrDefault(model,'date',datestr(now,29)))]; %#ok<DATST,TNOW1>
if ~isfield(model,'annotation') || ~isstruct(model.annotation)
    return
end
%The known fields in a fixed order, then all others in alphabetical order; readYAMLmodel
%keeps any key
fields={'defaultLB','defaultUB','givenName','familyName','authors','email',...
    'organization','taxonomy','note','sourceUrl'};
fields=[fields reshape(setdiff(fieldnames(model.annotation),fields),1,[])];
for i=1:numel(fields)
    if isfield(model.annotation,fields{i}) && ~isempty(model.annotation.(fields{i}))
        text=[text metaLine(fields{i},model.annotation.(fields{i}))]; %#ok<AGROW>
    end
end
end

function value=valueOrDefault(model,field,default)
if isfield(model,field) && ~isempty(model.(field))
    value=model.(field);
else
    value=default;
end
end

function line=metaLine(key,value)
if islogical(value)
    if value; value='true'; else; value='false'; end
elseif isnumeric(value)
    value=formatNumbers(value(1));
    value=value{1};
else
    value=yamlText({char(value)});
    value=value{1};
end
line=['  - ' key ': ' value newline];
end

function texts=formatNumbers(values)
% The shortest text that reads back as exactly the same number, with ".0" for a whole
% number (1000.0, 2.0, 0.3333333333333333).
%Each different bit pattern is formatted once, which keeps 0 and -0 apart
[patterns,~,index]=unique(typecast(double(full(values(:))),'uint64'));
numbers=typecast(patterns,'double');
texts=cell(numel(numbers),1);
for i=1:numel(numbers)
    x=numbers(i);
    if isinf(x)
        texts{i}='.inf';
        if x<0
            texts{i}='-.inf';
        end
    elseif x==floor(x) && abs(x)<1e16
        texts{i}=sprintf('%.1f',x);
    else
        for digits=15:17
            texts{i}=sprintf('%.*g',digits,x);
            if str2double(texts{i})==x
                break
            end
        end
    end
end
texts=texts(index(:));
end

function texts=yamlText(texts)
% Text as YAML scalars, one per element. A text is double-quoted if a plain scalar would
% be read as another type (number, boolean, null, date) or is not valid (indicator
% character first, ": " or " #" inside, white space at the ends, line breaks). The YAML 1.1
% booleans y, n, yes, no, on and off are quoted in any case. Lines are never folded.
otherType=['^(true|True|TRUE|false|False|FALSE)$|' ...
    '^([Yy]|[Nn]|[Yy][Ee][Ss]|[Nn][Oo]|[Oo][Nn]|[Oo][Ff][Ff])$|' ...
    '^[-+]?[0-9][0-9_]*\.[0-9_]*([eE][-+]?[0-9]+)?$|' ...
    '^[-+]?[0-9][0-9_]*[eE][-+]?[0-9]+$|' ...
    '^[-+]?\.[0-9_]+([eE][-+][0-9]+)?$|' ...
    '^[-+]?\.(inf|Inf|INF)$|' ...
    '^\.(nan|NaN|NAN)$|' ...
    '^[-+]?0b[01_]+$|' ...
    '^[-+]?0o?[0-7_]+$|' ...
    '^[-+]?[0-9_]+$|' ...
    '^[-+]?0x[0-9a-fA-F_]+$|' ...
    '^(~|[Nn]ull|NULL)$|' ...
    '^[0-9]{4}-[0-9]{2}-[0-9]{2}$'];
notPlain=['^[#,\[\]{}&*!|>''"%@`]|^[?:-]([ \t\n\r]|$)|^[ \t\n\r]|[ \t\n\r]$|' ...
    '[\n\r]|:([ \t\n\r]|$)|[ \t\n\r]#'];
texts=texts(:);
isQuoted=cellfun(@isempty,texts);
isQuoted=isQuoted | ~cellfun(@isempty,regexp(texts,otherType,'once')) ...
    | ~cellfun(@isempty,regexp(texts,notPlain,'once'));
if any(isQuoted)
    quoted=strrep(strrep(texts(isQuoted),'\','\\'),'"','\"');
    quoted=strrep(strrep(quoted,newline,'\n'),char(13),'\r');
    texts(isQuoted)=joinTexts({'"'},quoted,{'"'});
end
end
