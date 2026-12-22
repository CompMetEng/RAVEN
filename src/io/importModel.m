function model=importModel(varargin)
% importModel  Import a constraint-based model from an SBML file.
%
% Name-Value Arguments
% --------------------
% fileName : char
%     a SBML file to import. A dialog window opens if no file name is
%     specified.
% removeExcMets : logical
%     true to remove exchange metabolites from the imported model (default
%     true).
% removePrefix : logical
%     true to remove identifier prefixes when loading the model: G_ for
%     genes, R_ for reactions, M_ for metabolites, and C_ for compartments.
%     The prefix of a type is removed only if all identifiers of that type
%     contain it (default true).
% supressWarnings : logical
%     true to suppress warnings about the model structure and about
%     prefixes that are removed (default false).
%
% Returns
% -------
% model : struct
%     imported model structure with fields:
%
%     - id : model ID
%     - name : name of model contents
%     - annotation : additional information about model
%     - rxns : reaction ids
%     - mets : metabolite ids
%     - S : stoichiometric matrix
%     - lb : lower bounds
%     - ub : upper bounds
%     - rev : reversibility vector
%     - c : objective coefficients
%     - b : equality constraints for the metabolite equations
%     - comps : compartment ids
%     - compNames : compartment names
%     - compOutside : the id (as in comps) for the compartment surrounding
%       each of the compartments
%     - compMiriams : structure with MIRIAM information about the
%       compartments
%     - rxnNames : reaction description
%     - rxnComps : compartments for reactions
%     - grRules : reaction to gene rules in text form
%     - rxnGeneMat : reaction-to-gene mapping in sparse matrix form
%     - subSystems : subsystem name for each reaction
%     - eccodes : EC-codes for the reactions
%     - rxnMiriams : structure with MIRIAM information about the reactions
%     - rxnNotes : reaction notes
%     - rxnReferences : reaction references
%     - rxnConfidenceScores : reaction confidence scores
%     - rxnDeltaG : reaction Gibbs free energy, from the `deltaG` notes
%       field (the convention that exportModel writes and raven-toolbox
%       reads and writes; omitted if no reaction has one)
%     - genes : list of all genes
%     - geneComps : compartments for genes
%     - geneMiriams : structure with MIRIAM information about the genes
%     - geneShortNames : gene alternative names (for example ERG10)
%     - proteins : protein associated to each gene
%     - metNames : metabolite description
%     - metComps : compartments for metabolites
%     - inchis : InChI-codes for metabolites
%     - metFormulas : metabolite chemical formula
%     - metMiriams : structure with MIRIAM information about the metabolites
%     - metCharges : metabolite charge
%     - metDeltaG : metabolite Gibbs free energy, from the `deltaG` notes
%       field (the convention that exportModel writes and raven-toolbox
%       reads and writes; omitted if no metabolite has one)
%     - unconstrained : true if the metabolite is an exchange metabolite
%
% Examples
% --------
%     model = importModel(fileName, removeExcMets, removePrefix, supressWarnings);
%
% Notes
% -----
% checkModelStruct checks the consistency of the imported model and raises
% warnings about problems in the model structure. supressWarnings skips this
% check.
%
% RAVEN maximises the objective. The coefficients of an SBML objective of the
% type minimize are imported with the opposite sign.

p=parseRAVENargs(varargin, {'fileName',[]; 'removeExcMets',[]; 'removePrefix',[]; 'supressWarnings',false});
fileName=p.fileName; removeExcMets=p.removeExcMets; removePrefix=p.removePrefix; supressWarnings=p.supressWarnings;
if isempty(fileName)
    [fileName, pathName] = uigetfile({'*.xml;*.sbml'}, 'Please select the model file');
    if fileName == 0
        error('You should select a model file')
    else
        fileName = fullfile(pathName,fileName);
    end
end
fileName=char(fileName);
if isempty(removeExcMets)
    removeExcMets=true;
end

if isempty(removePrefix)
    removePrefix=true;
end

fileName=checkFileExistence(fileName,1);
% If path contains non-ASCII characters, copy file to tempdir first, as
% libSBML is known to have problems with this on Windows:
% https://sbml.org/software/libsbml/libsbml-docs/known-pitfalls/#matlab-on-windows-has-issues-with-unicode-filenames
if ispc && any(double(fileName)>128)
    [~,originalFile,ext] = fileparts(fileName);
    tempFile = fullfile(tempdir,[originalFile ext]);
    copyfile(fileName,tempFile);
    fileName = tempFile;
end

%Set a canonical order of the model fields
model=[];
model.id=[];
model.name=[];
model.annotation=[];
model.rxns={};
model.mets={};
model.S=[];
model.lb=[];
model.ub=[];
model.rev=[];
model.c=[];
model.b=[];
model.comps={};
model.compNames={};
model.compOutside={};
model.compMiriams={};
model.rxnNames={};
model.rxnComps=[];
model.grRules={};
model.rxnGeneMat=[];
model.subSystems={};
model.eccodes={};
model.rxnMiriams={};
model.rxnNotes={};
model.rxnReferences={};
model.rxnConfidenceScores=[];
model.genes={};
model.geneComps=[];
model.geneMiriams={};
model.geneShortNames={};
model.proteins={};
model.metNames={};
model.metComps=[];
model.inchis={};
model.metFormulas={};
model.metMiriams={};
model.metCharges=[];
model.unconstrained=[];

%Load the model using libSBML
if isempty(which('raven_sbml.TranslateSBML'))
    error('RAVEN:missingBinary','The libSBML files are missing. Run checkRaven or downloadRavenBinaries(''libsbml'') to download them.');
end
[modelSBML,errorMsg] = raven_sbml.TranslateSBML(fileName,0,0,[1 1]);
if exist('tempFile','var')
    delete(tempFile)
end

if isempty(modelSBML)
    EM=['There is a problem with the SBML file. Try using the SBML Validator at http://sbml.org/Facilities/Validator.\nlibSBML reports: ', errorMsg.message];
    error('RAVEN:badInput', '%s', EM);
end

%RAVEN only supports SBML Level 3 Version 1 with the FBC version 2 package.
if ~(isfield(modelSBML,'SBML_level') && isequal(modelSBML.SBML_level,3) && ...
        isfield(modelSBML,'SBML_version') && isequal(modelSBML.SBML_version,1) && ...
        isfield(modelSBML,'fbc_version') && isequal(modelSBML.fbc_version,2))
    EM=['importModel only supports SBML Level 3 Version 1 with the FBC '...
        'version 2 package. Convert the model to this format first (for '...
        'example with another tool), or use an older RAVEN version to '...
        'import it.'];
    error('RAVEN:badInput', '%s', EM);
end

%Retrieve compartment names and IDs
compartmentNames=cell(numel(modelSBML.compartment),1);
compartmentIDs=cell(numel(modelSBML.compartment),1);
compartmentOutside=cell(numel(modelSBML.compartment),1);
compartmentMiriams=cell(numel(modelSBML.compartment),1);

if isfield(modelSBML.compartment,'sboTerm') && isscalar(unique([modelSBML.compartment.sboTerm]))
    %If all the SBO terms are identical, do not add them to compMiriams
    modelSBML.compartment = rmfield(modelSBML.compartment,'sboTerm');
end

for i=1:numel(modelSBML.compartment)
    compartmentNames{i}=modelSBML.compartment(i).name;
    compartmentIDs{i}=modelSBML.compartment(i).id;
    if isfield(modelSBML.compartment(i),'outside')
        if ~isempty(modelSBML.compartment(i).outside)
            compartmentOutside{i}=modelSBML.compartment(i).outside;
        else
            compartmentOutside{i}='';
        end
    else
        compartmentOutside{i}=[];
    end

    if isfield(modelSBML.compartment(i),'annotation')
        compartmentMiriams{i}=parseMiriam(modelSBML.compartment(i).annotation);
    else
        compartmentMiriams{i}=[];
    end

    if isfield(modelSBML.compartment(i),'sboTerm') && ~(modelSBML.compartment(i).sboTerm==-1)
        compartmentMiriams{i} = addSBOtoMiriam(compartmentMiriams{i},modelSBML.compartment(i).sboTerm);
    end
end

%If there are no compartment names then use compartment id as name
if all(cellfun(@isempty,compartmentNames))
    compartmentNames=compartmentIDs;
end

%Retrieve info on metabolites
nSpecies=numel(modelSBML.species);
metaboliteNames=cell(nSpecies,1);
metaboliteIDs=cell(nSpecies,1);
metaboliteCompartments=cell(nSpecies,1);
metaboliteUnconstrained=zeros(nSpecies,1);
metaboliteFormula=cell(nSpecies,1);
metaboliteInChI=cell(nSpecies,1);
metaboliteMiriams=cell(nSpecies,1);
metaboliteCharges=NaN(nSpecies,1);
metaboliteDeltaG=NaN(nSpecies,1);

%Gene information is collected from fbc_geneProduct further below
geneMiriams={};
geneShortNames={};
proteins={};

%In FBC v2 all species are metabolites; genes are stored as fbc_geneProduct
%and are handled separately below.
metSBOs = zeros(nSpecies,1);
%Regex of compartment names, later to be used to remove from metabolite
%names if present as suffix.
escapedCompNames = regexptranslate('escape',{modelSBML.compartment.name});
regexCompNames = ['\s?\[((' strjoin(escapedCompNames,')|(') '))\]$'];
for i=1:numel(modelSBML.species)
    metaboliteNames{i,1}=modelSBML.species(i).name;
    metaboliteIDs{i,1}=modelSBML.species(i).id;
    metaboliteCompartments{i,1}=modelSBML.species(i).compartment;
    metaboliteUnconstrained(i,1)=modelSBML.species(i).boundaryCondition;

    %For each metabolite retrieve the formula and the InChI code if
    %available First add the InChI code and the formula from the
    %InChI. This allows for overwriting the formula by setting the
    %actual formula field
    if ~isempty(modelSBML.species(i).annotation)
        %Get the formula if available
        startString='>InChI=';
        endString='</in:inchi>';
        formStart=strfind(modelSBML.species(i).annotation,startString);
        if isempty(formStart)
            startString='InChI=';
            endString='"/>';
        end
        formStart=strfind(modelSBML.species(i).annotation,startString);
        if ~isempty(formStart)
            formStart=formStart(1);
            formEnd=strfind(modelSBML.species(i).annotation,endString);
            formEndIndex=find(formEnd>formStart, 1 );
            formula=modelSBML.species(i).annotation(formStart+numel(startString):formEnd(formEndIndex)-1);
            metaboliteInChI{i,1}=formula;

            %The composition is most often present between the
            %first and second "/" in the model. In some simple
            %molecules, such as salts, there is no second "/". The
            %formula is then assumed to be to the end of the string
            compositionIndexes=strfind(formula,'/');
            if numel(compositionIndexes)>1
                metaboliteFormula{i,1}=...
                    formula(compositionIndexes(1)+1:compositionIndexes(2)-1);
            else
                if isscalar(compositionIndexes)
                    %Probably a simple molecule which can have only
                    %one conformation
                    metaboliteFormula{i,1}=...
                        formula(compositionIndexes(1)+1:numel(formula));
                else
                    metaboliteFormula{i,1}='';
                end
            end
        elseif isfield(modelSBML.species(i),'fbc_chemicalFormula')
            metaboliteInChI{i,1}='';
            if ~isempty(modelSBML.species(i).fbc_chemicalFormula)
                %Cannot extract InChi from formula, so remains
                %empty
                metaboliteFormula{i,1}=modelSBML.species(i).fbc_chemicalFormula;
            else
                metaboliteFormula{i,1}='';
            end
        else
            metaboliteInChI{i,1}='';
            metaboliteFormula{i,1}='';
        end

        %Get Miriam info
        metMiriam=parseMiriam(modelSBML.species(i).annotation);
        metaboliteMiriams{i,1}=metMiriam;
    else
        metaboliteInChI{i,1}='';
        metaboliteFormula{i,1}='';
        metaboliteMiriams{i,1}=[];
    end
    %Get SBO term. One entry per species, always, so metSBOs stays aligned
    %with metaboliteNames below even when some species have no SBO term;
    %-1 (SBML's own "unset" value) marks those.
    if isfield(modelSBML.species(i),'sboTerm') && ~(modelSBML.species(i).sboTerm==-1)
        metSBOs(i,1) = modelSBML.species(i).sboTerm;
    else
        metSBOs(i,1) = -1;
    end

    %Remove trailing [compartment] from metabolite name if present
    metaboliteNames{i,1}=regexprep(metaboliteNames{i,1},regexCompNames,'');
    if isfield(modelSBML.species(i),'fbc_charge')
        if ~isempty(modelSBML.species(i).fbc_charge) && modelSBML.species(i).isSetfbc_charge
            metaboliteCharges(i,1)=double(modelSBML.species(i).fbc_charge);
        else
            metaboliteCharges(i,1)=NaN;
        end
    else
        metaboliteCharges(i,1)=NaN;
    end
    %deltaG: same <p>deltaG: VALUE</p> notes convention exportModel writes
    %and raven-toolbox reads/writes -- see RAVEN#724.
    %str2double('')==NaN, matching metaboliteDeltaG's own NaN default.
    if isfield(modelSBML.species(i),'notes')
        metaboliteDeltaG(i,1)=str2double(parseNote(modelSBML.species(i).notes,'deltaG'));
    else
        metaboliteDeltaG(i,1)=NaN;
    end
    %Additional information from FBC format Chemical formula
    if isfield(modelSBML.species(i),'fbc_chemicalFormula')
        if ~isempty(modelSBML.species(i).fbc_chemicalFormula)
            metaboliteFormula{i,1}=modelSBML.species(i).fbc_chemicalFormula;
        end
    end
end

%Add SBO terms to metabolite miriam fields
if numel(unique(metSBOs)) > 1
    for i = 1:numel(metaboliteNames)
        if metSBOs(i) ~= -1
            metaboliteMiriams{i} = addSBOtoMiriam(metaboliteMiriams{i},metSBOs(i));
        end
    end
end

%Retrieve info on reactions
reactionNames=cell(numel(modelSBML.reaction),1);
reactionIDs=cell(numel(modelSBML.reaction),1);
subsystems=cell(numel(modelSBML.reaction),1);
eccodes=cell(numel(modelSBML.reaction),1);
eccodes(:,:)=cellstr('');
rxnconfidencescores=NaN(numel(modelSBML.reaction),1);
rxndeltag=NaN(numel(modelSBML.reaction),1);
rxnreferences=cell(numel(modelSBML.reaction),1);
rxnreferences(:,:)=cellstr('');
rxnnotes=cell(numel(modelSBML.reaction),1);
rxnnotes(:,:)=cellstr('');
grRules=cell(numel(modelSBML.reaction),1);
grRules(:,:)=cellstr('');
rxnComps=zeros(numel(modelSBML.reaction),1);
rxnMiriams=cell(numel(modelSBML.reaction),1);
reactionReversibility=zeros(numel(modelSBML.reaction),1);
reactionUB=zeros(numel(modelSBML.reaction),1);
reactionLB=zeros(numel(modelSBML.reaction),1);
reactionObjective=zeros(numel(modelSBML.reaction),1);

%Construct the stoichiometric matrix while the reaction info is read.
%Accumulated as (row,col,value) triples and assembled into a sparse
%matrix in one pass at the end (sparse() sums duplicate (row,col)
%triples, matching the +'d accumulation below), rather than allocating a
%dense (mets x rxns) matrix, which for a genome-scale model can be
%hundreds of MB even though S is typically >95% sparse.
nStoichEntries=sum(arrayfun(@(r) numel(r.reactant)+numel(r.product),modelSBML.reaction));
sMet=cell(nStoichEntries,1);
sCol=zeros(nStoichEntries,1);
sVal=zeros(nStoichEntries,1);
sN=0;

counter=0;
%The bounds are ids of parameters that are defined for the whole model
hasBounds=~isempty(modelSBML.reaction) && isfield(modelSBML.reaction,'fbc_lowerFluxBound');
if hasBounds
    parameterValue={modelSBML.parameter(:).value}';
    boundIDs=[{modelSBML.reaction.fbc_lowerFluxBound};{modelSBML.reaction.fbc_upperFluxBound}];
    boundIDs(cellfun(@isempty,boundIDs))={''};
    [isParameter,boundIndex]=ismember(boundIDs,{modelSBML.parameter(:).id});
    if any(~isParameter(:))
        EM='The flux bounds of the following reactions are not defined as parameters of the model:';
        error('RAVEN:badInput','%s',ravenList(EM,{modelSBML.reaction(any(~isParameter,1)).id}));
    end
end

if isfield(modelSBML.reaction,'sboTerm') && isscalar(unique([modelSBML.reaction.sboTerm]))
    %If all the SBO terms are identical, do not add them to rxnMiriams
    modelSBML.reaction = rmfield(modelSBML.reaction,'sboTerm');
end

for i=1:numel(modelSBML.reaction)

    counter=counter+1;

    reactionNames{counter}=modelSBML.reaction(i).name;

    reactionIDs{counter}=modelSBML.reaction(i).id;
    reactionReversibility(counter)=modelSBML.reaction(i).reversible;

    if hasBounds
        reactionLB(counter)=parameterValue{boundIndex(1,i)};
        reactionUB(counter)=parameterValue{boundIndex(2,i)};
    else
        if reactionReversibility(counter)==true
            reactionLB(counter)=-inf;
        else
            reactionLB(counter)=0;
        end
        reactionUB(counter)=inf;
        reactionObjective(counter)=0;
    end

    %Find the associated gene if available. In FBC v2 gene association data
    %is stored in the fbc_geneProductAssociation field.
    if isfield(modelSBML.reaction(i),'fbc_geneProductAssociation')
        if ~isempty(modelSBML.reaction(i).fbc_geneProductAssociation) && ~isempty(modelSBML.reaction(i).fbc_geneProductAssociation.fbc_association)
            grRules{counter}=modelSBML.reaction(i).fbc_geneProductAssociation.fbc_association.fbc_association;
        end
    end

    %Add reaction compartment
    rxnComp='';
    if isfield(modelSBML.reaction(i),'compartment')
        if ~isempty(modelSBML.reaction(i).compartment)
            rxnComp=modelSBML.reaction(i).compartment;
        end
    end
    if ~isempty(rxnComp)
        %Find it in the compartment list
        [~, J]=ismember(rxnComp,compartmentIDs);
        rxnComps(counter)=J;
    end


    miriamStruct=parseMiriam(modelSBML.reaction(i).annotation);
    rxnMiriams{counter}=miriamStruct;
    if isfield(modelSBML.reaction(i),'notes')
        %parseNote joins several SUBSYSTEM notes on a reaction with ';',
        %so split on it, or a reaction with more than one subsystem ends
        %up with a single subsystem literally named "a;b"
        subsystems{counter,1}=strtrim(strsplit(parseNote(modelSBML.reaction(i).notes,'SUBSYSTEM'),';'));
        subsystems{counter,1}(cellfun('isempty',subsystems{counter,1})) = [];
        if strfind(modelSBML.reaction(i).notes,'Confidence Level')
            confScore = parseNote(modelSBML.reaction(i).notes,'Confidence Level');
            if isempty(confScore)
                confScore = 0;
            end
            rxnconfidencescores(counter)=str2double(confScore);
        end
        rxnreferences{counter,1}=parseNote(modelSBML.reaction(i).notes,'AUTHORS');
        rxnnotes{counter,1}=parseNote(modelSBML.reaction(i).notes,'NOTES');
        %deltaG: same <p>deltaG: VALUE</p> notes convention exportModel
        %writes and raven-toolbox reads/writes -- see RAVEN#724.
        %str2double('')==NaN, matching rxndeltag's own NaN default.
        rxndeltag(counter)=str2double(parseNote(modelSBML.reaction(i).notes,'deltaG'));
    end

    %Get SBO terms
    if isfield(modelSBML.reaction(i),'sboTerm') && ~(modelSBML.reaction(i).sboTerm==-1)
        rxnMiriams{counter} = addSBOtoMiriam(rxnMiriams{counter}, modelSBML.reaction(i).sboTerm);
    end

    %Get ec-codes
    eccode='';
    if ~isempty(modelSBML.reaction(i).annotation)
        if strfind(modelSBML.reaction(i).annotation,'http://identifiers.org/ec-code')
            eccode=parseAnnotation(modelSBML.reaction(i).annotation,'http://identifiers.org/','/','ec-code');
        elseif strfind(modelSBML.reaction(i).annotation,'https://identifiers.org/ec-code')
            eccode=parseAnnotation(modelSBML.reaction(i).annotation,'https://identifiers.org/','/','ec-code');
        end
    end
    eccodes{counter}=eccode;

    %Add all reactants
    for j=1:numel(modelSBML.reaction(i).reactant)
        %External metabolites will be removed at a later stage
        sN=sN+1;
        sMet{sN}=modelSBML.reaction(i).reactant(j).species;
        sCol(sN)=counter;
        sVal(sN)=modelSBML.reaction(i).reactant(j).stoichiometry*-1;
    end

    %Add all products
    for j=1:numel(modelSBML.reaction(i).product)
        sN=sN+1;
        sMet{sN}=modelSBML.reaction(i).product(j).species;
        sCol(sN)=counter;
        sVal(sN)=modelSBML.reaction(i).product(j).stoichiometry;
    end
end

[isSpecies,sRow]=ismember(sMet,metaboliteIDs);
if ~all(isSpecies)
    j=find(~isSpecies,1);
    EM=['Could not find metabolite ' sMet{j} ' in reaction ' reactionIDs{sCol(j)}];
    error('RAVEN:badInput', '%s', EM);
end

%if FBC, objective function is separately defined. Multiple objective
%functions can be defined, one is set as active
if isfield(modelSBML, 'fbc_activeObjective')
    obj=modelSBML.fbc_activeObjective;
    for i=1:numel(modelSBML.fbc_objective)
        if strcmp(obj,modelSBML.fbc_objective(i).fbc_id)
            if ~isempty(modelSBML.fbc_objective(i).fbc_fluxObjective)
                %fbc_fluxObjective is a struct array when the objective is
                %a combination of more than one reaction; indexing it
                %directly would silently keep only the first
                fluxObjective=modelSBML.fbc_objective(i).fbc_fluxObjective;
                if strncmpi(modelSBML.fbc_objective(i).fbc_type,'min',3)
                    direction=-1;
                else
                    direction=1;
                end
                for k=1:numel(fluxObjective)
                    idx=ismember(reactionIDs,fluxObjective(k).fbc_reaction);
                    reactionObjective(idx)=direction*fluxObjective(k).fbc_coefficient;
                end
            end
        end
    end
end

%subSystems can be stored as groups instead of, or as well as, in annotations
if isfield(modelSBML,'groups_group')
    for i=1:numel(modelSBML.groups_group)
        groupreactions={modelSBML.groups_group(i).groups_member(:).groups_idRef};
        [~, idx] = ismember(groupreactions, reactionIDs);
        groupName = modelSBML.groups_group(i).groups_name;
        if isempty(groupName)
            continue
        end
        for j=reshape(idx(idx>0),1,[]) % Members that are not reactions are skipped
            if isempty(subsystems{j}) % First subsystem
                subsystems{j} = {groupName};
            elseif ~any(strcmp(subsystems{j},groupName))
                subsystems{j} = [subsystems{j}, {groupName}];
            end
        end
    end
end

%Shrink the structures if complex-forming reactions had to be skipped
reactionNames=reactionNames(1:counter);
reactionIDs=reactionIDs(1:counter);
subsystems=subsystems(1:counter);
eccodes=eccodes(1:counter);
rxnconfidencescores=rxnconfidencescores(1:counter);
rxndeltag=rxndeltag(1:counter);
rxnreferences=rxnreferences(1:counter);
rxnnotes=rxnnotes(1:counter);
grRules=grRules(1:counter);
rxnMiriams=rxnMiriams(1:counter);
reactionReversibility=reactionReversibility(1:counter);
reactionUB=reactionUB(1:counter);
reactionLB=reactionLB(1:counter);
reactionObjective=reactionObjective(1:counter);

model.name=modelSBML.name;
model.id=modelSBML.id;
model.rxns=reactionIDs;
model.mets=metaboliteIDs;
model.S=sparse(sRow(1:sN),sCol(1:sN),sVal(1:sN),numel(metaboliteIDs),counter);
model.lb=reactionLB;
model.ub=reactionUB;
model.rev=reactionReversibility;
model.c=reactionObjective;
model.b=zeros(numel(metaboliteIDs),1);
model.comps=compartmentIDs;
model.compNames=compartmentNames;
model.rxnConfidenceScores=rxnconfidencescores;
model.rxnReferences=rxnreferences;
model.rxnNotes=rxnnotes;
model.rxnDeltaG=rxndeltag;

%Load annotation if available. If there are several authors, only the first
%author credentials are imported
if isfield(modelSBML,'annotation')
    endString='</';
    I=strfind(modelSBML.annotation,endString);
    J=strfind(modelSBML.annotation,'<vCard:Family>');
    if any(J)
        model.annotation.familyName=xmlUnescape(modelSBML.annotation(J(1)+14:I(find(I>J(1),1))-1));
    end
    J=strfind(modelSBML.annotation,'<vCard:Given>');
    if any(J)
        model.annotation.givenName=xmlUnescape(modelSBML.annotation(J(1)+13:I(find(I>J(1),1))-1));
    end
    J=strfind(modelSBML.annotation,'<vCard:EMAIL>');
    if any(J)
        model.annotation.email=xmlUnescape(modelSBML.annotation(J(1)+13:I(find(I>J(1),1))-1));
    end
    J=strfind(modelSBML.annotation,'<vCard:Orgname>');
    if any(J)
        model.annotation.organization=xmlUnescape(modelSBML.annotation(J(1)+15:I(find(I>J(1),1))-1));
    end
    %The annotation can also link to other databases
    taxonomy=regexp(modelSBML.annotation,'"https?://identifiers\.org/taxonomy[/:](\w+)"','tokens','once');
    if ~isempty(taxonomy)
        model.annotation.taxonomy=['taxonomy/' taxonomy{1}];
    end
end
if isfield(modelSBML,'notes')
    startString=strfind(modelSBML.notes,'xhtml">');
    endString=strfind(modelSBML.notes,'</body>');
    if any(startString) && any(endString)
        note=modelSBML.notes(startString(1)+7:endString-1);
        note=strtrim(regexprep(note,'<p.*?>|</p.*?>',''));
        %A note with other tags stays XHTML
        if isempty(regexp(note,'</\w+>|/>','once'))
            note=xmlUnescape(note);
        end
        %exportModel writes this note if the model has no annotation
        if ~startsWith(note,'This file was generated using the exportModel function in RAVEN Toolbox')
            model.annotation.note=note;
        end
    end
end

if any(~cellfun(@isempty,compartmentOutside))
    model.compOutside=compartmentOutside;
end

model.rxnNames=reactionNames;
model.metNames=metaboliteNames;

%Match the compartments for metabolites
[~, J]=ismember(metaboliteCompartments,model.comps);
model.metComps=J;

%If any gene associations have been loaded, build the gene list
if ~all(cellfun(@isempty,grRules))
    %If fbc_geneProduct exists, follow the specified gene order, such
    %that matching geneShortNames in function below will work
    if isfield(modelSBML,'fbc_geneProduct')
        genes={modelSBML.fbc_geneProduct.fbc_id};

        %Get gene Miriams from fbc_geneProduct
        if isempty(geneMiriams)
            geneMiriams = cell(numel(genes),1);
            if isfield(modelSBML.fbc_geneProduct,'sboTerm') && isscalar(unique([modelSBML.fbc_geneProduct.sboTerm]))
                %If all the SBO terms are identical, do not add them to geneMiriams
                modelSBML.fbc_geneProduct = rmfield(modelSBML.fbc_geneProduct,'sboTerm');
            end
            for i = 1:numel(genes)
                geneMiriams{i}=parseMiriam(modelSBML.fbc_geneProduct(i).annotation);
                if isfield(modelSBML.fbc_geneProduct(i),'sboTerm') && ~(modelSBML.fbc_geneProduct(i).sboTerm==-1)
                    geneMiriams{i} = addSBOtoMiriam(geneMiriams{i},modelSBML.fbc_geneProduct(i).sboTerm);
                end
            end
        end
        proteins={modelSBML.fbc_geneProduct.fbc_name};
    else
        genes=getGenesFromGrRules(grRules);
    end
    model.genes=genes;
    model.grRules=grRules;
    [grRules,rxnGeneMat] = standardizeGrRules(model,true);
    model.grRules = grRules;
    model.rxnGeneMat = rxnGeneMat;
end

if all(cellfun(@isempty,geneShortNames))
    if isfield(modelSBML,'fbc_geneProduct')
        %Iterate fbc_geneProduct directly: genes is only assigned above
        %when grRules is non-empty, but fbc_geneProduct can be present
        %(even as an empty list) regardless of that.
        for i=1:numel(modelSBML.fbc_geneProduct)
            geneID=modelSBML.fbc_geneProduct(i).fbc_id;
            label=modelSBML.fbc_geneProduct(i).fbc_label;
            if any(strcmp(label,{geneID,regexprep(geneID,'^G_','')}))
                %The label is mandatory: that of a gene without short name is its id
                geneShortNames{i,1}='';
            elseif ~isempty(label)
                geneShortNames{i,1}=label;
            elseif ~isempty(modelSBML.fbc_geneProduct(i).fbc_name)
                geneShortNames{i,1}=modelSBML.fbc_geneProduct(i).fbc_name;
            else
                geneShortNames{i,1}='';
            end
        end
    end
end

%If any InChIs have been loaded
if any(~cellfun(@isempty,metaboliteInChI))
    model.inchis=metaboliteInChI;
end

%If any formulas have been loaded
if any(~cellfun(@isempty,metaboliteFormula))
    model.metFormulas=metaboliteFormula;
end

%If any charges have been loaded
if ~isempty(metaboliteCharges)
    model.metCharges=metaboliteCharges;
end

%If any deltaG values have been loaded
if ~isempty(metaboliteDeltaG) && ~all(isnan(metaboliteDeltaG))
    model.metDeltaG=metaboliteDeltaG;
end

%If any gene short names have been loaded
if any(~cellfun(@isempty,geneShortNames))
    model.geneShortNames=geneShortNames;
end

%If any Miriam strings for compartments have been loaded
if any(~cellfun(@isempty,compartmentMiriams))
    model.compMiriams=compartmentMiriams;
end

%If any Miriam strings for metabolites have been loaded
if any(~cellfun(@isempty,metaboliteMiriams))
    model.metMiriams=metaboliteMiriams;
end

%If any subsystems have been loaded
if any(~cellfun(@isempty,subsystems))
    model.subSystems=subsystems;
end
if any(rxnComps)
    if all(rxnComps)
        model.rxnComps=rxnComps;
    else
        if supressWarnings==false
            EM='The compartments for the following reactions could not be matched. Ignoring reaction compartment information';
            warning('RAVEN:warning', '%s', ravenList(EM,model.rxns(rxnComps==0)));
        end
    end
end

%If any ec-codes have been loaded
if any(~cellfun(@isempty,eccodes))
    model.eccodes=eccodes;
end

%If any Miriam strings for reactions have been loaded
if any(~cellfun(@isempty,rxnMiriams))
    model.rxnMiriams=rxnMiriams;
end

%If any Miriam strings for genes have been loaded
if any(~cellfun(@isempty,geneMiriams))
    model.geneMiriams=geneMiriams;
end

%If any protein strings have been loaded
if any(~cellfun(@isempty,proteins))
    proteins = reshape(proteins,[],1);
    model.proteins=proteins;
end

model.unconstrained=metaboliteUnconstrained;

%Convert SBML IDs back into their original strings. Here we are using part
%from convertSBMLID, originating from the COBRA Toolbox
model.rxns=regexprep(model.rxns,'__([0-9]+)__','${char(str2num($1))}');
model.mets=regexprep(model.mets,'__([0-9]+)__','${char(str2num($1))}');
model.comps=regexprep(model.comps,'__([0-9]+)__','${char(str2num($1))}');
model.grRules=regexprep(model.grRules,'__([0-9]+)__','${char(str2num($1))}');
model.genes=regexprep(model.genes,'__([0-9]+)__','${char(str2num($1))}');
model.id=regexprep(model.id,'__([0-9]+)__','${char(str2num($1))}');

if removePrefix
    [model, hasChanged]=removeIdentifierPrefix(model);
    if ~isempty(hasChanged) && supressWarnings==false
        warning('RAVEN:warning', '%s', ravenList(['The following fields have prefixes removed from all entries. '...
            'If this is undesired, run importModel with removePrefix as false. Example: '...
            'importModel(''filename.xml'',[],false);'],hasChanged))
    end
end

%Remove unused fields
if isempty(model.annotation)
    model=rmfield(model,'annotation');
end
if isempty(model.compOutside)
    model=rmfield(model,'compOutside');
end
if isempty(model.compMiriams)
    model=rmfield(model,'compMiriams');
end
if isempty(model.rxnComps)
    model=rmfield(model,'rxnComps');
end
if isempty(model.grRules)
    model=rmfield(model,'grRules');
end
if isempty(model.rxnGeneMat)
    model=rmfield(model,'rxnGeneMat');
end
if isempty(model.subSystems)
    model=rmfield(model,'subSystems');
else
    model.subSystems(cellfun(@isempty,subsystems))={{''}};
    % If all subSystems have single entries, then unnest them
    if all(cellfun(@(x) iscell(x) && isscalar(x), model.subSystems))
        model.subSystems = transpose([model.subSystems{:}]);
    end
end
if isempty(model.eccodes)
    model=rmfield(model,'eccodes');
end
if isempty(model.rxnMiriams)
    model=rmfield(model,'rxnMiriams');
end
if cellfun(@isempty,model.rxnNotes)
    model=rmfield(model,'rxnNotes');
end
if cellfun(@isempty,model.rxnReferences)
    model=rmfield(model,'rxnReferences');
end
if isempty(model.rxnConfidenceScores) || all(isnan(model.rxnConfidenceScores))
    model=rmfield(model,'rxnConfidenceScores');
end
if isempty(model.rxnDeltaG) || all(isnan(model.rxnDeltaG))
    model=rmfield(model,'rxnDeltaG');
end
if isempty(model.genes)
    model=rmfield(model,'genes');
elseif isrow(model.genes)
    model.genes=transpose(model.genes);
end
if isempty(model.geneComps)
    model=rmfield(model,'geneComps');
end
if isempty(model.geneMiriams)
    model=rmfield(model,'geneMiriams');
end
if isempty(model.geneShortNames)
    model=rmfield(model,'geneShortNames');
end
if isempty(model.proteins)
    model=rmfield(model,'proteins');
end
if isempty(model.inchis)
    model=rmfield(model,'inchis');
end
if isempty(model.metFormulas)
    model=rmfield(model,'metFormulas');
end
if isempty(model.metMiriams)
    model=rmfield(model,'metMiriams');
end
%Unlike inchis/metFormulas/metMiriams above, metCharges always gets one
%entry per metabolite (NaN where SBML had no fbc_charge), so it is never
%literally empty; drop it only when none of those entries are real, not
%when they are all genuinely zero (any(zeros)==false would remove a
%field of real, all-neutral charges; any(NaN)==true would keep an
%all-unset field)
if all(isnan(model.metCharges))
    model=rmfield(model,'metCharges');
end

%This just removes the grRules if no genes have been loaded
if ~isfield(model,'genes') && isfield(model,'grRules')
    model=rmfield(model,'grRules');
end

%Print warnings about bad structure
if supressWarnings==false
    checkModelStruct(model,false);
end

if removeExcMets==true
    model=simplifyModel(model);
end
end

function fieldContent=parseNote(searchString,fieldName)
%The function obtains the particular information from "notes" field, using
%fieldName as the dummy string

fieldContent='';

if strfind(searchString,fieldName)
    [~,targetString] = regexp(searchString,['<p>' fieldName '.*?</p>'],'tokens','match');
    targetString=regexprep(targetString,'<p>|</p>','');
    targetString=regexprep(targetString,[fieldName, ':'],'');
    for i=1:numel(targetString)
        fieldContent=[fieldContent ';' xmlUnescape(strtrim(targetString{1,i}))]; %#ok<AGROW>
    end
    fieldContent=regexprep(fieldContent,'^;|;$','');
else
    fieldContent='';
end
end

function fieldContent=parseAnnotation(searchString,startString,midString,fieldName)

fieldContent='';

%Removing whitespace characters from the ending strings, which may occur in
%several cases
searchString=regexprep(searchString,'" />','"/>');
[~,targetString] = regexp(searchString,['<rdf:li rdf:resource="' startString fieldName midString '.*?"/>'],'tokens','match');
targetString=regexprep(targetString,'<rdf:li rdf:resource="|"/>','');
targetString=regexprep(targetString,startString,'');
targetString=regexprep(targetString,[fieldName midString],'');

for i=1:numel(targetString)
    fieldContent=[fieldContent ';' strtrim(targetString{1,i})];
end

fieldContent=regexprep(fieldContent,'^;|;$','');
end

function miriamStruct=parseMiriam(searchString)
%Generates miriam structure from annotation field

miriamStruct=[];
if ~contains(searchString,'://identifiers.org/')
    return
end

links=regexp(searchString,'<rdf:li rdf:resource="([^"]*)"\s*/>','tokens');
if isempty(links)
    return
end
links=[links{:}];
%The InChI and the EC numbers have their own fields
links=regexprep(links(:),'^https?://identifiers\.org/','');
links=links(cellfun(@isempty,regexp(links,'^(inchi|ec-code)[/:]','once')));
if isempty(links)
    return
end

names=links;
values=links;
for i=1:numel(links)
    %Namespace and identifier are separated by the first slash, or else by the first colon
    splitAt=find(links{i}=='/',1);
    if isempty(splitAt)
        splitAt=find(links{i}==':',1);
    end
    if ~isempty(splitAt)
        names{i}=links{i}(1:splitAt-1);
        values{i}=xmlUnescape(links{i}(splitAt+1:end));
    end
end
miriamStruct.name=regexprep(names,'^obo\.','');
miriamStruct.value=values;
end

function miriam = addSBOtoMiriam(miriam,sboTerm)
%Appends SBO term to miriam structure

sboTerm = {['SBO:' sprintf('%07u',sboTerm)]};  % convert to proper format
if isempty(miriam)
    miriam.name = {'sbo'};
    miriam.value = sboTerm;
elseif any(strcmp('sbo',miriam.name))
    currSbo = strcmp('sbo',miriam.name);
    miriam.value(currSbo) = sboTerm;
else
    miriam.name(end+1) = {'sbo'};
    miriam.value(end+1) = sboTerm;
end
end
