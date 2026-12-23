function model=readYAMLmodel(varargin)
% readYAMLmodel  Read a model structure from a YAML file.
%
% Reads a yaml file in the cobra-format model yaml structure that
% writeYAMLmodel writes.
%
% Name-Value Arguments
% --------------------
% fileName : char
%     a model file in yaml file format. A dialog window opens if no file
%     name is specified.
% verbose : logical
%     true to print the progress (default false).
%
% Returns
% -------
% model : struct
%     a model structure.
%
% Examples
% --------
%     model = readYAMLmodel(fileName, verbose);
p=parseRAVENargs(varargin, {'fileName',[]; 'verbose',false});
fileName=p.fileName; verbose=p.verbose;
if isempty(fileName)
    [fileName, pathName] = uigetfile({'*.yml;*.yaml'}, 'Please select the model file');
    if fileName == 0
        error('You should select a model file')
    else
        fileName = fullfile(pathName,fileName);
    end
end

if ~isfile(fileName)
    error('Yaml file %s cannot be found', string(fileName));
end

if verLessThan('matlab','9.9') %readlines introduced 2020b
    fid=fopen(fileName);
    line_raw=cell(1000000,1);
    i=1;
    while ~feof(fid)
        line_raw{i}=fgetl(fid);
        i=i+1;
    end
    line_raw(i:end)=[];
    line_raw=string(line_raw);
    fclose(fid);
else
    line_raw=readlines(fileName);
end
% If entry is broken over multiple lines (a folded scalar --- some YAML
% writers wrap a plain or single-quoted scalar that would exceed a
% configured width), concatenate the continuation onto the previous line.
% Assumes at
% least 6 leading spaces to avoid metaData being concatenated.
%
% A continuation line is recognised by NOT starting with '- ': every real
% entry in this format, at every nesting depth (including a nested list
% under a key, e.g. an annotation sub-entry indented 6+ spaces), is itself
% introduced with a list-item marker (a dash followed by a space, or a dash
% ending the line), while a folded scalar's continuation is raw text with no
% list-item marker of its own. Such text can itself start with a dash, as in
% a KEGG reaction name wrapped before "-epoxidizing)".
newLine=regexp(line_raw,'^ {6,}((?!-(\s|$))\S.*)','tokenExtents');
brokenLine=find(~cellfun('isempty',newLine));
for i=flip(1:numel(brokenLine))
    extraLine = char(line_raw(brokenLine(i)));
    extraLine = extraLine(newLine{brokenLine(i)}{1}(1):end);
    % deblank, not strtrim: only the trailing whitespace is spurious (e.g.
    % "- inchis: " with nothing after the colon on this line); the leading
    % indentation must survive untouched for the key-detection regex below.
    line_raw{brokenLine(i)-1} = strjoin({deblank(line_raw{brokenLine(i)-1}),extraLine},' ');
end
line_raw(brokenLine)=[];

line_key = regexprep(line_raw,'^ *-? ([^:]+)(:)($| .*)','$1');
line_key = regexprep(line_key,'(.*!!omap)|(---)|( {4,}.*)','');

line_value = regexprep(line_raw, '.*:$','');
% Captures everything after "key: " verbatim, quotes and all; any wrapping
% quotes are left in place here and removed next by the anchored-pair
% strip below, which handles both quote styles.
line_value = regexprep(line_value, '[^":]+: (.+)$','$1');
% The list-marker strip must run before quote detection below, not after:
% a quoted *list item* (e.g. a pubmed id under an annotation block,
% `        - "10714900"`) still has its leading "- " attached at this
% point, so the anchored ^".*"$/^'.*'$ checks --- which require the quote
% to be the very first character --- would never match it, leaving the
% quotes on the value uninspected and unescaped. Stripping the marker
% first means a quoted list item's value starts directly with the quote
% character, the same shape as a quoted `key: "value"` scalar, so the
% existing anchored logic below already handles both without further
% changes.
line_value = regexprep(line_value, '^ {4,}- ','');
% A quoted list item is text as a whole, also with ": " in it.
isQuotedItem = ~cellfun('isempty', regexp(line_raw, '^ {4,}- (["'']).*\1$', 'once'));
if any(isQuotedItem)
    line_key(isQuotedItem) = "";
    line_value(isQuotedItem) = regexprep(line_raw(isQuotedItem), '^ +- ', '');
end
% Strips wrapping quotes, either style, but only a matching pair anchored
% at both ends of the value --- not every quote character in it. Some
% writers single-quote anything YAML requires quoting (a value that would
% otherwise parse as a date/number/boolean, or one containing a character
% with special meaning), where RAVEN's own writer only ever double-quotes,
% so both styles must be handled here. Anchoring (rather than a global
% strip) also preserves a genuine apostrophe in an unquoted value, e.g.
% "yeast's hexokinase reaction" --- only the wrapping pair is a delimiter,
% not every quote-like character.
wasSingleQuoted = ~cellfun('isempty', regexp(line_value, '^''.*''$', 'once'));
wasDoubleQuoted = ~cellfun('isempty', regexp(line_value, '^".*"$', 'once'));
line_value = regexprep(line_value, '^(["''])(.*)\1$','$2');
line_value(wasSingleQuoted) = unescapeYAML(line_value(wasSingleQuoted), '''');
line_value(wasDoubleQuoted) = unescapeYAML(line_value(wasDoubleQuoted), '"');
line_value(strcmp(line_value,'''''')) = {''};
line_value(strcmp(line_value,line_raw)) = {''};
% Number of leading spaces. The lines are read one by one below, which is
% faster from cell arrays than from string arrays.
indent = strlength(line_raw) - strlength(strip(line_raw,'left',' '));
line_raw = cellstr(line_raw);
line_key = cellstr(line_key);
line_value = cellstr(line_value);

modelFields =   {'id',char();...
               'name',char();...
        'description',char();...
            'version',char();...
               'date',char();...
         'annotation',struct();...
               'rxns',{};...
           'rxnNames',{};...
               'mets',{};...
           'metNames',{};...
                  'S',sparse([]);...
                 'lb',{};... %Changed to double in the end.
                 'ub',{};... %Changed to double in the end.
                'rev',{};... %Changed to double in the end.
                  'c',[];...
                  'b',cell(0,0);... %Changed to double in the end.
              'genes',cell(0,0);...
            'grRules',cell(0,0);...
         'rxnGeneMat',sparse([]);...
           'rxnComps',cell(0,0);... %Changed to double in the end.
         'subSystems',cell(0,0);...
            'eccodes',cell(0,0);...
         'rxnMiriams',cell(0,0);...
          'rxnDeltaG',{};... %Changed to double in the end.
           'rxnNotes',cell(0,0);...
      'rxnReferences',cell(0,0);...
'rxnConfidenceScores',cell(0,0);...
           'metComps',cell(0,0);... %Changed to double in the end.
             'inchis',cell(0,0);...
          'metSmiles',cell(0,0);...
        'metFormulas',cell(0,0);...
         'metMiriams',cell(0,0);...
          'metDeltaG',{};... %Changed to double in the end.
         'metCharges',cell(0,0);... %Changed to double in the end.
           'metNotes',cell(0,0);...
              'comps',cell(0,0);...
          'compNames',cell(0,0);...
        'compOutside',cell(0,0);...
        'compMiriams',cell(0,0);...
          'geneComps',cell(0,0);... %Changed to double in the end.
        'geneMiriams',cell(0,0);...
     'geneShortNames',cell(0,0);...
       'proteins',cell(0,0);...
      'unconstrained',cell(0,0);... %Changed to double in the end.
            'metFrom',cell(0,0);...
            'rxnFrom',cell(0,0)};
for i=1:size(modelFields,1)
    model.(modelFields{i,1})=modelFields{i,2};
end

% If GECKO model — accept both the legacy `geckoLight` (inside metaData)
% and the alternate top-level `gecko_light` key.
if any(contains(line_key,'geckoLight')) || any(contains(line_key,'gecko_light'))
    isGECKO=true;
    ecFields = {'geckoLight', false;...
                      'rxns', {};...
                      'kcat', {};...
                    'source', cell(0,0);...
                     'notes', cell(0,0);...
                   'eccodes', cell(0,0);...
                     'genes', cell(0,0);...
                   'enzymes', cell(0,0);...
                        'mw', cell(0,0);...
                  'sequence', cell(0,0);...
                     'concs', cell(0,0);...
                 'rxnEnzMat', []};
    for i=1:size(ecFields,1)
        model.ec.(ecFields{i,1})=ecFields{i,2};
    end
    ecGecko=cell(25000,2);      ecGeckoNo=1;
    enzStoich=cell(100000,3);   enzStoichNo=1;
else
    isGECKO=false;
end

section = 0;
readList = '';
metMiriams=cell(100000,3);   metMirNo=1;
rxnMiriams=cell(100000,3);   rxnMirNo=1;
geneMiriams=cell(100000,3);  genMirNo=1;
compMiriams=cell(1000,3);    compMirNo=1;
subSystems=cell(100000,2);   subSysNo=1;
eccodes=cell(100000,2);      ecCodeNo=1;
equations=cell(100000,3);    equatiNo=1;

for i=1:numel(line_key)
    tline_raw = line_raw{i};
    tline_key = line_key{i};
    tline_value = line_value{i};
    % import different sections — accept the !!omap-tagged variant as
    % well, so a file using that tag is recognized too.
    switch tline_raw
        case {'- metaData:', '- metaData: !!omap'}
            section = 1;
            if verbose
                fprintf('\t%d\n', section);
            end
            continue % Go to next line
        case '- metabolites:'
            section = 2;
            if verbose
                fprintf('\t%d\n', section);
            end
            pos=0;
            continue
        case '- reactions:'
            section = 3;
            if verbose
                fprintf('\t%d\n', section);
            end
            pos=0;
            continue
        case '- genes:'
            section = 4;
            if verbose
                fprintf('\t%d\n', section);
            end
            pos=0;
            continue
        case '- genes: []'
            % Flow-style empty list: a gene-less model. No entries follow,
            % so there is nothing to switch into --- the next recognised
            % header is matched fresh on the next iteration regardless of
            % what `section` is left as.
            continue
        case {'- compartments: !!omap', '- compartments:'}
            section = 5;
            if verbose
                fprintf('\t%d\n', section);
            end
            pos=0;
            continue
        case '- ec-rxns:'
            section = 6;
            if verbose
                fprintf('\t%d\n', section);
            end
            pos=0;
            continue
        case '- ec-enzymes:'
            section = 7;
            if verbose
                fprintf('\t%d\n', section);
            end
            pos=0;
            continue
    end

    % Alternate root-level keys (id, name, version, gecko_light), written
    % at the top level with no metaData section. RAVEN's own writer
    % normally puts them inside metaData, but we accept both layouts so a
    % YAML file using the top-level convention can be ingested directly.
    if indent(i) < 2
        switch tline_key
            case 'id'
                if isempty(model.id), model.id = tline_value; end
                continue
            case 'name'
                if isempty(model.name), model.name = tline_value; end
                continue
            case 'version'
                if ~isfield(model,'version') || isempty(model.version)
                    model.version = tline_value;
                end
                continue
            case 'gecko_light'
                if isGECKO && strcmp(tline_value,'true')
                    model.ec.geckoLight = true;
                end
                continue
        end
        % Any other root key, such as the notes and annotation of the model
        % that cobrapy writes, ends the section. Its content is skipped.
        if startsWith(tline_raw,'- ')
            if any(strcmp(tline_key,{'metaData','metabolites','reactions','genes','ec-rxns','ec-enzymes'})) ...
                    && ~strcmp(tline_value,'[]')
                error('RAVEN:badInput','%s',['Unknown entry in yaml file: ' tline_raw])
            end
            section = 0;
            continue
        end
    end

    % skip over empty keys
    if isempty(tline_raw) || (isempty(tline_key) && contains(tline_raw,'!!omap'))
        continue;
    end
    
    % import metaData
    if section == 1
        switch tline_key
            case {'short_name','id'} %short_name used by human-GEM
                model.id = tline_value;
            case 'name'
                model.name = tline_value;                
            case 'full_name' %used by human-GEM
                model.description = tline_value;
            case 'version'
                model.version = tline_value;
            case 'date'
                model.date = tline_value;                
            case 'taxonomy'
                model.annotation.taxonomy = tline_value;
            case {'description','note'} %description used by human-GEM
                model.annotation.note = tline_value;
            case 'github'
                model.annotation.sourceUrl = tline_value;
            case 'sourceUrl'
                model.annotation.sourceUrl = tline_value;                
            case 'givenName'
                model.annotation.givenName = tline_value;
            case 'familyName'
                model.annotation.familyName = tline_value;
            case 'authors'
                model.annotation.authorList = tline_value;
            case 'email'
                model.annotation.email = tline_value;
            case 'organization'
                model.annotation.organization = tline_value;
            case {'geckoLight','gecko_light'}
                if strcmp(tline_value,'true')
                    model.ec.geckoLight = true;
                end
            otherwise
                % Caller-specific provenance key with no RAVEN-defined slot
                % (e.g. a tool-specific `_version` key): preserve it instead
                % of silently dropping it, so a write/read round trip is
                % lossless. Mirrors writeYAMLmodel.m's symmetric fallback,
                % which emits any model.annotation field not in its own
                % fixed list.
                if isvarname(tline_key)
                    model.annotation.(tline_key) = tline_value;
                end
        end; continue
    end

    % import metabolites:
    if section == 2
        % The lines of a notes map are indented below the entry's own
        % fields; their keys are not entry fields, whatever their name.
        if strcmp(readList, 'notes') && indent(i) > noteIndent
            model = appendNote(model, 'metNotes', tline_key, tline_value, pos);
            continue
        end
        switch tline_key
            case 'id'
                pos = pos + 1;
                model = readFieldValue(model, 'mets', tline_value,pos);
                readList=''; miriamKey='';
            case 'name'
                model = readFieldValue(model, 'metNames', tline_value, pos);
                readList=''; miriamKey='';
            case 'compartment'
                model = readFieldValue(model, 'metComps', tline_value, pos);
                readList=''; miriamKey='';
            case 'formula'
                model = readFieldValue(model, 'metFormulas', tline_value, pos);
                readList=''; miriamKey='';
            case 'charge'
                model = readFieldValue(model, 'metCharges', tline_value, pos);
                readList=''; miriamKey='';
            case 'notes'
                % A notes map (other tools' keys, as cobrapy and
                % raven-toolbox write them) is read into the note text.
                if isempty(tline_value) || strcmp(tline_value, '!!omap')
                    readList = 'notes';
                    noteIndent = indent(i);
                else
                    model = readFieldValue(model, 'metNotes', tline_value, pos);
                    readList=''; miriamKey='';
                end
            case 'inchis'
                model = readFieldValue(model, 'inchis', tline_value, pos);
                readList=''; miriamKey='';
            case 'smiles'
                % Top-level (legacy MATLAB) and inside-annotation (current
                % writer) layouts both land here. The current writer
                % always emits smiles as a block list, even for a single
                % value; a state distinct from 'annotation'
                % ('smilesInAnnotation') reads that list so that once it
                % ends this can resume annotation gathering rather than
                % getting stuck treating every later line in the same
                % annotation block as another smiles entry. A single-line
                % "smiles: value" (legacy, or empty tline_value absent)
                % doesn't reset readList — preserves the annotation
                % gathering state if SMILES is nested inside the
                % annotation block alongside other entries.
                if isempty(tline_value)
                    readList = 'smilesInAnnotation';
                else
                    model = readFieldValue(model, 'metSmiles', tline_value, pos);
                end
            case 'deltaG'
                model = readFieldValue(model, 'metDeltaG', tline_value, pos);
                readList=''; miriamKey='';
            case 'metFrom'
                model = readFieldValue(model, 'metFrom', tline_value, pos);
                readList=''; miriamKey='';
            case 'annotation'
                readList = 'annotation';
            otherwise
                switch readList
                    case 'annotation'
                        [metMiriams, miriamKey, metMirNo] = gatherAnnotation(pos,metMiriams,tline_key,tline_value,miriamKey,metMirNo);
                    case 'smilesInAnnotation'
                        % A bare list item ("- OC(=O)...") has no colon,
                        % so tline_key is empty --- still inside the list.
                        % Anything else is the annotation block's next
                        % entry, not another smiles value: the list has
                        % ended (RAVEN keeps only one smiles per
                        % metabolite, so a second list item, if any,
                        % simply overwrites the first).
                        if isempty(tline_key)
                            model = readFieldValue(model, 'metSmiles', regexprep(tline_value,'^ +- "?(.*)"?$','$1'), pos);
                        else
                            readList = 'annotation';
                            [metMiriams, miriamKey, metMirNo] = gatherAnnotation(pos,metMiriams,tline_key,tline_value,miriamKey,metMirNo);
                        end
                    otherwise
                        error(['Unknown entry in yaml file: ' tline_raw])
                end
        end; continue
    end

    % import reactions:
    if section == 3
        % The lines of a notes map are indented below the entry's own
        % fields; their keys are not entry fields, whatever their name.
        if strcmp(readList, 'notes') && indent(i) > noteIndent
            model = appendNote(model, 'rxnNotes', tline_key, tline_value, pos);
            continue
        end
        switch tline_key
            case 'id'
                pos = pos + 1;
                model = readFieldValue(model, 'rxns', tline_value,pos);
                readList=''; miriamKey='';
            case 'name'
                model = readFieldValue(model, 'rxnNames', tline_value, pos);
                readList=''; miriamKey='';
            case 'lower_bound'
                model.lb(pos,1) = {tline_value};
                readList=''; miriamKey='';
            case 'upper_bound'
                model.ub(pos,1) = {tline_value};
                readList=''; miriamKey='';
            case 'rev'
                model.rev(pos,1) = {tline_value};
                readList=''; miriamKey='';
            case 'gene_reaction_rule'
                model = readFieldValue(model, 'grRules', tline_value, pos);
                readList=''; miriamKey='';
            case {'notes','rxnNotes'}
                % `notes` is the canonical reaction-side key; `rxnNotes`
                % is the legacy RAVEN MATLAB key, kept here for
                % backward-compatible reads.
                if isempty(tline_value) || strcmp(tline_value, '!!omap')
                    readList = 'notes';
                    noteIndent = indent(i);
                else
                    model = readFieldValue(model, 'rxnNotes', tline_value, pos);
                    readList=''; miriamKey='';
                end
            case 'rxnFrom'
                model = readFieldValue(model, 'rxnFrom', tline_value, pos);
                readList=''; miriamKey='';
            case 'deltaG'
                model = readFieldValue(model, 'rxnDeltaG', tline_value, pos);
                readList=''; miriamKey='';                
            case 'objective_coefficient'
                model.c(pos,1) = str2double(tline_value);
                readList=''; miriamKey='';
            case 'references'
                model = readFieldValue(model, 'rxnReferences', tline_value, pos);
                readList=''; miriamKey='';
            case 'confidence_score'
                model = readFieldValue(model, 'rxnConfidenceScores', tline_value, pos);
                readList=''; miriamKey='';
            case 'eccodes'
                if isempty(tline_value)
                    readList = 'eccodes';
                else
                    eccodes(ecCodeNo,1:2)={pos,tline_value};
                    ecCodeNo=ecCodeNo+1;
                end
            case 'ec-code'
                % EC numbers emitted inside the `annotation` block
                % (current writer). Captured into model.eccodes the same
                % way metabolite `smiles` is pulled out of the annotation
                % block; the legacy top-level `eccodes` key above is still
                % accepted for older files. A block list of codes follows
                % when the value is empty, read via a state distinct from
                % the legacy 'eccodes' above ('eccodesInAnnotation', not
                % 'eccodes') specifically so that once the list ends this
                % can resume annotation gathering rather than getting
                % stuck treating every later line in the same annotation
                % block as another EC code.
                if isempty(tline_value)
                    readList = 'eccodesInAnnotation';
                else
                    eccodes(ecCodeNo,1:2)={pos,tline_value};
                    ecCodeNo=ecCodeNo+1;
                end
            case 'subsystem'
                if isempty(tline_value)
                    readList = 'subsystem';
                else
                    subSystems(subSysNo,1:2)={pos,tline_value};
                    subSysNo=subSysNo+1;
                end
            case 'metabolites'
                readList = 'equation';
            case 'annotation'
                readList = 'annotation';
                
            otherwise
                switch readList
                    case 'eccodes'
                        eccodes(ecCodeNo,1:2)={pos,regexprep(tline_value,'^ +- "?(.*)"?$','$1')};
                        ecCodeNo=ecCodeNo+1;
                    case 'eccodesInAnnotation'
                        % A bare list item ("- 1.1.2.4") has no colon, so
                        % tline_key is empty --- still inside the list.
                        % Anything else is the annotation block's next
                        % entry (e.g. "kegg.reaction: ..."), not another
                        % EC code: the list has ended, so resume normal
                        % annotation gathering for this line and all that
                        % follow, instead of silently absorbing them here.
                        if isempty(tline_key)
                            eccodes(ecCodeNo,1:2)={pos,regexprep(tline_value,'^ +- "?(.*)"?$','$1')};
                            ecCodeNo=ecCodeNo+1;
                        else
                            readList = 'annotation';
                            [rxnMiriams, miriamKey,rxnMirNo] = gatherAnnotation(pos,rxnMiriams,tline_key,tline_value,miriamKey,rxnMirNo);
                        end
                    case 'subsystem'
                        subSystems(subSysNo,1:2)={pos,regexprep(tline_value,'^ +- "?(.*)"?$','$1')};
                        subSysNo=subSysNo+1;
                    case 'annotation'
                        [rxnMiriams, miriamKey,rxnMirNo] = gatherAnnotation(pos,rxnMiriams,tline_key,tline_value,miriamKey,rxnMirNo);
                    case 'equation'
                        coeff = sscanf(tline_value,'%f');
                        equations(equatiNo,1:3)={pos,tline_key,coeff};
                        equatiNo=equatiNo+1;
                    otherwise
                        error(['Unknown entry in yaml file: ' tline_raw])
                end
        end; continue
    end

    % import genes:
    if section == 4
        % The model has no field for the notes that cobrapy writes for genes.
        if strcmp(readList, 'notes') && indent(i) > noteIndent
            continue
        end
        switch tline_key
            case 'id'
                pos = pos + 1;
                model = readFieldValue(model, 'genes', tline_value, pos);
                readList = '';
                miriamKey = '';
            case 'name'
                model = readFieldValue(model, 'geneShortNames', tline_value, pos);
            case 'protein'
                model = readFieldValue(model, 'proteins', tline_value, pos);
            case 'notes'
                readList = 'notes';
                noteIndent = indent(i);
            case 'annotation'
                readList = 'annotation';
            otherwise
                switch readList
                    case 'annotation'
                        [geneMiriams, miriamKey,genMirNo] = gatherAnnotation(pos,geneMiriams,tline_key,tline_value,miriamKey,genMirNo);
                    otherwise
                        error(['Unknown entry in yaml file: ' tline_raw])
                end
        end; continue
    end

    % import compartments:
    if section == 5
        switch tline_key
            case 'annotation'
                readList = 'annotation';
            otherwise
                % Annotation entries are indented deeper than the
                % compartment they belong to, so anything at compartment
                % level ends the annotation and starts a new compartment.
                if strcmp(readList,'annotation') && indent(i) >= 6
                    [compMiriams, miriamKey, compMirNo] = gatherAnnotation(pos,compMiriams,tline_key,tline_value,miriamKey,compMirNo);
                else
                    pos = pos + 1;
                    model.comps(end+1,1) = {tline_key};
                    model.compNames(end+1,1) = {tline_value};
                    readList = ''; miriamKey = '';
                end
        end; continue
    end

    % import ec reaction info
    if section == 6
        switch tline_key
            case 'id'
                pos = pos + 1;
                model.ec = readFieldValue(model.ec, 'rxns', tline_value, pos);
                readList='';
            case 'kcat'
                model.ec = readFieldValue(model.ec, 'kcat', tline_value, pos);
                readList='';
            case 'source'
                model.ec = readFieldValue(model.ec, 'source', tline_value, pos);
                readList='';
            case 'notes'
                model.ec = readFieldValue(model.ec, 'notes', tline_value, pos);
                readList='';
            case 'eccodes'
                if isempty(tline_value)
                    readList = 'eccodes';
                else
                    ecGecko(ecGeckoNo,1:2)={pos,tline_value};
                    ecGeckoNo=ecGeckoNo+1;
                end
            case 'enzymes'
                readList = 'enzStoich';
            otherwise
                switch readList
                    case 'eccodes'
                        ecGecko(ecGeckoNo,1:2)={pos,regexprep(tline_value,'^ +- "?(.*)"?$','$1')};
                        ecGeckoNo=ecGeckoNo+1;
                    case 'enzStoich'
                        coeff = sscanf(tline_value,'%f');
                        enzStoich(enzStoichNo,1:3)={pos,tline_key,coeff};
                        enzStoichNo=enzStoichNo+1;
                    otherwise
                        error(['Unknown entry in yaml file: ' tline_raw])
                end
        end; continue
    end

    % import ec enzyme info
    if section == 7
        switch tline_key
            case 'genes'
                pos = pos + 1;
                model.ec = readFieldValue(model.ec, 'genes', tline_value, pos);
            case 'enzymes'
                model.ec = readFieldValue(model.ec, 'enzymes', tline_value, pos);
            case 'mw'
                model.ec = readFieldValue(model.ec, 'mw', tline_value, pos);
            case 'sequence'
                model.ec = readFieldValue(model.ec, 'sequence', tline_value, pos);
            case 'concs'
                model.ec = readFieldValue(model.ec, 'concs', tline_value, pos);
            otherwise
                error(['Unknown entry in yaml file: ' tline_raw])
        end; continue
    end
end

%Combine the entries of each metabolite, reaction, gene and compartment
model.metMiriams = combineMiriams(metMiriams);
model.rxnMiriams = combineMiriams(rxnMiriams);
model.geneMiriams = combineMiriams(geneMiriams);
model.compMiriams = combineMiriams(compMiriams);
[owner,first,last] = entryBlocks(subSystems);
for i=1:numel(owner)
    model.subSystems{owner(i),1} = subSystems(first(i):last(i),2);
end
[owner,first,last] = entryBlocks(eccodes);
if ~isempty(owner)
    model.eccodes(1:owner(end),1) = {''};
end
for i=1:numel(owner)
    model.eccodes{owner(i),1} = strjoin(eccodes(first(i):last(i),2),';');
end

% follow-up data processing
if verbose
    fprintf('\nimporting completed\nfollow-up processing...');
end
[~, model.metComps] = ismember(model.metComps, model.comps);
[~, model.geneComps] = ismember(model.geneComps, model.comps);
[~, model.rxnComps] = ismember(model.rxnComps, model.comps);
% A metabolite with no explicit compartment is still ismember'd above (it
% parses as ''), so it resolves to 0 -- not the "assume first compartment"
% default the emptyOrFill call further down intends -- unless it happens
% to be the trailing metabolite in the file, the only case emptyOrFill
% actually reaches (it only extends a too-short array, and ismember has
% already made this one full-length). Catch every 0 here so the default
% applies regardless of position, not just at the end of the list.
model.metComps(model.metComps==0) = 1;

% Fill S-matrix
rxnIdx = cellfun('isempty', equations(:,1));
equations(rxnIdx,:) = '';
rxnIdx = cell2mat(equations(:,1));
[~,metIdx] = ismember(equations(:,2),model.mets);
coeffs = cell2mat(equations(:,3));
% The size is that of the model, so that a metabolite or reaction without
% coefficients at the end of the file keeps its row or column.
model.S=sparse(numel(model.mets),numel(model.rxns));
linearIndices = sub2ind([numel(model.mets), numel(model.rxns)],metIdx,rxnIdx);
model.S(linearIndices) = coeffs;

% Convert strings to numeric
model.metCharges = str2double(model.metCharges);
model.lb = str2double(model.lb);
model.ub = str2double(model.ub);
model.rxnConfidenceScores = str2double(model.rxnConfidenceScores);
model.b = zeros(length(model.mets),1);
model.metDeltaG = str2double(model.metDeltaG);
model.rxnDeltaG = str2double(model.rxnDeltaG);

% Fill some other fields
model.annotation.defaultLB = min(model.lb);
model.annotation.defaultUB = max(model.ub);
%A file without any bounds gets the usual ones
if ~isempty(model.rxns) && ~any(~isnan(model.lb))
    model.annotation.defaultLB = -1000;
end
if ~isempty(model.rxns) && ~any(~isnan(model.ub))
    model.annotation.defaultUB = 1000;
end
%No LB reported = min, no UB reported = max, no rev reported = from LB and UB
model.lb = fillMissing(model.lb,numel(model.rxns),model.annotation.defaultLB);
model.ub = fillMissing(model.ub,numel(model.rxns),model.annotation.defaultUB);
model.rev = fillMissing(str2double(model.rev),numel(model.rxns),double(model.lb<0 & model.ub>0));

% Remove empty fields, otherwise fill to correct length
% Reactions
for i={'rxnNames','grRules','eccodes','rxnNotes','rxnReferences',...
       'rxnFrom','subSystems','rxnMiriams'} % Empty strings
   model = emptyOrFill(model,i{1},{''},'rxns');
end
for i={'c'} % Zeros
   model = emptyOrFill(model,i{1},0,'rxns',true);
end
for i={'rxnConfidenceScores','rxnDeltaG'} % NaNs
   model = emptyOrFill(model,i{1},NaN,'rxns');
end
for i={'rxnComps'} % Ones, assume first compartment
   model = emptyOrFill(model,i{1},1,'rxns');
end
% Metabolites
for i={'metNames','inchis','metFormulas','metMiriams','metFrom','metSmiles','metNotes'} % Empty strings
   model = emptyOrFill(model,i{1},{''},'mets');
end
for i={'unconstrained'} % Zeros
   model = emptyOrFill(model,i{1},0,'mets');
end
for i={'metCharges','metDeltaG'} % NaNs
    model = emptyOrFill(model,i{1},NaN,'mets');
 end
for i={'metComps'} % Ones, assume first compartment
   model = emptyOrFill(model,i{1},1,'mets');
end
% Genes
for i={'geneMiriams','geneShortNames','proteins'} % Empty strings
   model = emptyOrFill(model,i{1},{''},'genes');
end
for i={'geneComps'} % Ones, assume first compartment
   model = emptyOrFill(model,i{1},1,'genes');
end
% Comps
for i={'compNames','compMiriams'} % Empty strings
   model = emptyOrFill(model,i{1},{''},'comps');
end
for i={'compOutside'} % First comp
   model = emptyOrFill(model,i{1},model.comps{1},'comps');
end
% Single fields are kept, even if empty
% for i={'description','name','version','date','annotation'}
%     if isempty(model.(i{1}))
%         model = rmfield(model,i{1});
%     end
% end

if isfield(model,'subSystems')
% A reaction without subsystem holds [] or '' here: give it an empty entry,
% so every reaction keeps its place when the entries are flattened
    model.subSystems(cellfun(@isempty, model.subSystems)) = {{''}};
% If all entries are 1x1, then flatten
    if all(cellfun(@(x) numel(x) <= 1, model.subSystems))
        model.subSystems = cellfun(@(x) x{1}, model.subSystems, 'UniformOutput', false);
    end
end

% Make rxnGeneMat fields and map to the existing model.genes field
if isfield(model,'grRules')
    [genes, rxnGeneMat] = getGenesFromGrRules(model.grRules);
    model.rxnGeneMat = sparse(numel(model.rxns),numel(model.genes));
    [~,geneOrder] = ismember(genes,model.genes);
    if any(geneOrder == 0)
        error(['The grRules includes the following gene(s), that are not in '...
            'the list of model genes: ', genes{~geneOrder}])
    end
    model.rxnGeneMat(:,geneOrder) = rxnGeneMat;
else
    % Gene-less model: keep rxnGeneMat dimensionally consistent with the
    % number of reactions and genes, rather than leaving it empty.
    model.rxnGeneMat = sparse(numel(model.rxns),numel(model.genes));
end

% Finalize GECKO model
if isGECKO
    % Fill in empty fields and empty entries
    for i={'kcat','source','notes','eccodes'} % Even keep empty
        model.ec = emptyOrFill(model.ec,i{1},{''},'rxns',true);
    end
    for i={'enzymes','mw','sequence'}
        model.ec = emptyOrFill(model.ec,i{1},{''},'genes',true);
    end
    model.ec = emptyOrFill(model.ec,'concs',{'NaN'},'genes',true);
    % Change string to double
    for i={'kcat','mw','concs'}
        if isfield(model.ec,i{1})
            model.ec.(i{1}) = str2double(model.ec.(i{1}));
        end
    end
    % Fill rxnEnzMat
    rxnIdx              = cellfun('isempty', enzStoich(:,1));
    enzStoich(rxnIdx,:) = '';
    rxnIdx              = cell2mat(enzStoich(:,1));
    [~,enzIdx]          = ismember(enzStoich(:,2),model.ec.enzymes);
    coeffs              = cell2mat(enzStoich(:,3));
    model.ec.rxnEnzMat  = zeros(numel(model.ec.rxns), numel(model.ec.genes));
    linearIndices       = sub2ind([numel(model.ec.rxns), numel(model.ec.genes)], rxnIdx, enzIdx);
    model.ec.rxnEnzMat(linearIndices) = coeffs;
    %Parse ec-codes
    [owner,first,last] = entryBlocks(ecGecko);
    for i=1:numel(owner)
        model.ec.eccodes{owner(i),1} = strjoin(ecGecko(first(i):last(i),2),';');
    end
end

if verbose
    fprintf(' Done!\n');
end
end

function model = emptyOrFill(model,field,emptyEntry,type,keepEmpty)
if nargin<5
    keepEmpty=false;
end
if isnumeric(emptyEntry)
    emptyCells=isempty(model.(field));
else
    emptyCells=cellfun('isempty',model.(field));
end
if all(emptyCells) && ~keepEmpty
    model = rmfield(model, field);
elseif numel(model.(field))<numel(model.(type))
    model.(field)(end+1:numel(model.(type)),1)=emptyEntry;
end
end

function model = readFieldValue(model, fieldName, value, pos)
if numel(model.(fieldName))<pos-1
    model.(fieldName)(end+1:pos,1) = {''};
end
model.(fieldName)(pos,1) = {value};
end

function [owner,first,last] = entryBlocks(entries)
% The rows of entries that belong to each owner (first column): entries are in file order,
% so the rows of an owner follow each other. Rows without owner are unused.
owner = [entries{:,1}]';
if isempty(owner)
    owner = []; first = []; last = [];
    return
end
first = find([true; diff(owner)~=0]);
last = [first(2:end)-1; numel(owner)];
owner = owner(first);
end

function miriams = combineMiriams(entries)
miriams = cell(0,0);
[owner,first,last] = entryBlocks(entries);
if ~isempty(owner)
    miriams = cell(owner(end),1);
end
for i=1:numel(owner)
    rows = first(i):last(i);
    miriams{owner(i)} = struct('name',{entries(rows,2)},'value',{entries(rows,3)});
end
end

function values = fillMissing(values,n,default)
% Extend values to n elements and replace NaN by the default (one value, or one per element)
values(end+1:n,1) = NaN;
isMissing = isnan(values);
if isscalar(default)
    values(isMissing) = default;
else
    values(isMissing) = default(isMissing);
end
end

function model = appendNote(model, fieldName, key, value, pos)
% One line of a notes map: a 'note' entry adds its value (RAVEN's own note
% text), another entry adds 'key: value', a list item adds its value to the
% entry above it. Entries are separated by '; ', list items by ', '.
if strcmp(value, '!!omap')
    value = '';
end
text = '';
if numel(model.(fieldName)) >= pos
    text = model.(fieldName){pos};
end
if isempty(key)
    if isempty(text) || endsWith(text, ':')
        text = strtrim([text ' ' value]);
    else
        text = [text ', ' value];
    end
else
    if isempty(value)
        entry = [key ':'];
    elseif strcmp(key, 'note')
        entry = value;
    else
        entry = [key ': ' value];
    end
    if isempty(text)
        text = entry;
    else
        text = [text '; ' entry];
    end
end
model = readFieldValue(model, fieldName, text, pos);
end

function [miriams,miriamKey,entryNumber] = gatherAnnotation(pos,miriams,key,value,miriamKey,entryNumber)
if isempty(key)
    key=miriamKey;
else
    miriamKey=key;
end
if ~isempty(value)
    miriams(entryNumber,1:3) = {pos, key, strip(value)};
    entryNumber = entryNumber + 1;
end
end
