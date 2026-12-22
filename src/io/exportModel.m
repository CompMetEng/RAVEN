function exportModel(model,varargin)
% exportModel  Export a constraint-based model to an SBML file (L3V1 FBCv2).
%
% The file has no place for b, metSmiles, metNotes, rxnFrom, metFrom,
% geneFrom, geneComps and some less used fields: a warning names those that
% are not empty. Subsystems are written as groups. An objective with several
% reactions is written as one objective with several terms.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% fileName : char
%     file name to export the model to. A dialog window opens if no file name
%     is specified.
% neverPrefix : logical
%     true if prefixes are never added to identifiers, even if they start
%     with digits. This can result in invalid SBML files (default false).
% supressWarnings : logical
%     true if warnings should be suppressed. The check of the model
%     structure (checkModelStruct) is skipped, which can result in invalid
%     SBML files (default false).
% sortIds : logical
%     true to sort metabolites, reactions and genes alphabetically by their
%     identifiers (default false).
%
% Examples
% --------
%     exportModel(model, fileName, neverPrefix, supressWarnings, sortIds);

p=parseRAVENargs(varargin, {'fileName',[]; 'neverPrefix',[]; 'supressWarnings',[]; 'sortIds',[]});
fileName=p.fileName; neverPrefix=p.neverPrefix; supressWarnings=p.supressWarnings; sortIds=p.sortIds;
if isempty(which('raven_sbml.TranslateSBML'))
    error('RAVEN:missingBinary','The libSBML files are missing. Run checkRaven or downloadRavenBinaries(''libsbml'') to download them.');
end
if isempty(fileName)
    [fileName, pathName] = uiputfile({'*.xml;*.sbml'}, 'Select file for model export',[model.id '.xml']);
    if fileName == 0
        error('You should provide a file location')
    else
        fileName = fullfile(pathName,fileName);
    end
end
fileName=char(fileName);
if isempty(neverPrefix)
    neverPrefix=false;
end
if isempty(supressWarnings)
    supressWarnings=false;
end
if isempty(sortIds)
    sortIds=false;
end
if sortIds==true
    model=sortIdentifiers(model);
end

if isfield(model,'ec')
    warning("exportModel does not store information from the 'model.ec' structure. Use 'writeYAMLmodel(model)' to export all content from a GECKO model.")
end

%If no subSystems are defined, then no need to use groups package
[subSystemNames,subSystemRxns]=listSubsystems(model);
modelHasSubsystems=~isempty(subSystemNames);

%The default SBML format settings, which are used as input for appropriate
%libSBML functions to generate the blank SBML model structure before using
%exporting in with OutputSBML to xml file
sbmlLevel=3;
sbmlVersion=1;
sbmlPackages={'fbc'};
sbmlPackageVersions=2;
if modelHasSubsystems
    sbmlPackages={sbmlPackages,'groups'};
    sbmlPackageVersions=[sbmlPackageVersions,1];
end

%Check if the "unconstrained" field is still present. This shows if
%exchange metabolites have been removed
if ~isfield(model,'unconstrained')
    model.unconstrained=zeros(numel(model.mets),1);
end

%If model id and name do not exist, make sure that default
%strings are included
if ~isfield(model,'id')
    fprintf('WARNING: The model is missing the "id" field. Uses "blankID". \n');
    model.id='blankID';
end
if ~isfield(model,'name')
    fprintf('WARNING: The model is missing the "name" field. Uses "blankName". \n');
    model.name='blankName';
end

% Add prefixes if required
if ~neverPrefix
    [model,hasChanged] = addIdentifierPrefix(model);
    if ~isempty(hasChanged) && ~supressWarnings
        warning('RAVEN:warning', '%s', ravenList(['The following fields have one or more entries that do not start '...
            'with a letter or _ (conflicting with SBML specifications). Prefixes '...
            'are added to all entries in those fields:'],hasChanged))
    end
end

%Check the model structure
if supressWarnings==false
    checkModelStruct(model);
    warnLostFields(model,'SBML',{'rxns','lb','ub','c','grRules','rxnNames','eccodes',...
        'subSystems','rxnNotes','rxnReferences','rxnComps','rxnConfidenceScores',...
        'rxnDeltaG','rxnMiriams','mets','metComps','metNames','metFormulas','inchis',...
        'metCharges','metDeltaG','unconstrained','metMiriams','genes','geneShortNames',...
        'proteins','geneMiriams','comps','compNames','compMiriams'});
end

%Add several blank fields, if they do not exist already. This is to reduce
%the number of conditions below
if ~isfield(model,'compNames')
    model.compNames=model.comps;
end
if ~isfield(model,'metNames')
    model.metNames=model.mets;
end
if ~isfield(model,'rxnNames')
    model.rxnNames=cell(numel(model.rxns),1);
end
%libSBML ends the MATLAB session if one of these is empty but not text
for textField={'compNames','metNames','rxnNames','grRules'}
    if isfield(model,textField{1})
        model.(textField{1})(cellfun(@isempty,model.(textField{1})))={''};
    end
end
if ~isfield(model,'compMiriams')
    model.compMiriams=cell(numel(model.comps),1);
end
if ~isfield(model,'inchis')
    model.inchis=cell(numel(model.mets),1);
end
if ~isfield(model,'metFormulas')
    model.metFormulas=cell(numel(model.mets),1);
end
if ~isfield(model,'metMiriams')
    model.metMiriams=cell(numel(model.mets),1);
end
if ~isfield(model,'geneMiriams') && isfield(model,'genes')
    model.geneMiriams=cell(numel(model.genes),1);
end
if ~isfield(model,'geneShortNames') && isfield(model,'genes')
    model.geneShortNames=cell(numel(model.genes),1);
end
if ~isfield(model,'proteins') && isfield(model,'genes')
    model.proteins=cell(numel(model.genes),1);
end
if ~isfield(model,'eccodes')
    model.eccodes=cell(numel(model.rxns),1);
end
if ~isfield(model,'rxnReferences')
    model.rxnReferences=cell(numel(model.rxns),1);
end
if ~isfield(model,'rxnConfidenceScores')
    model.rxnConfidenceScores=NaN(numel(model.rxns),1);
end
if ~isfield(model,'rxnDeltaG')
    model.rxnDeltaG=NaN(numel(model.rxns),1);
end
if ~isfield(model,'rxnNotes')
    model.rxnNotes=cell(numel(model.rxns),1);
end
if ~isfield(model,'rxnMiriams')
    model.rxnMiriams=cell(numel(model.rxns),1);
end

%Convert ids to SBML-convenient format. This is to avoid the data loss when
%unsupported characters are included in ids. Here we are using part from
%convertSBMLID, originating from the COBRA Toolbox
model.rxns=regexprep(model.rxns,'([^0-9_a-zA-Z])','__${num2str($1+0)}__');
model.mets=regexprep(model.mets,'([^0-9_a-zA-Z])','__${num2str($1+0)}__');
model.comps=regexprep(model.comps,'([^0-9_a-zA-Z])','__${num2str($1+0)}__');
if isfield(model,'genes')
    problemGenes=find(~cellfun('isempty',regexp(model.genes,'([^0-9_a-zA-Z])')));
    originalGenes=model.genes(problemGenes);
    replacedGenes=regexprep(model.genes(problemGenes),'([^0-9_a-zA-Z])','__${num2str($1+0)}__');
    model.genes(problemGenes)=replacedGenes;
    if isfield(model,'grRules')
        model.grRules=mapRuleGenes(model.grRules,originalGenes,replacedGenes);
    end
end

%Generate an empty SBML structure
modelSBML=getSBMLStructure(sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
modelSBML.metaid=model.id;
modelSBML.id=regexprep(model.id,'([^0-9_a-zA-Z])','__${num2str($1+0)}__');
modelSBML.name=char(model.name);

if isfield(model,'annotation')
    if isfield(model.annotation,'note')
        note=regexprep(model.annotation.note,'<p>|</p>','');
        %A note with tags is XHTML already
        if isempty(regexp(note,'</\w+>|/>','once'))
            note=xmlEscape(note);
        end
        modelSBML.notes=['<notes><body xmlns="http://www.w3.org/1999/xhtml"><p>',note,'</p></body></notes>'];
    end
else
    modelSBML.notes='<notes><body xmlns="http://www.w3.org/1999/xhtml"><p>This file was generated using the exportModel function in RAVEN Toolbox 2 and OutputSBML in libSBML </p></body></notes>';
end

if isfield(model,'annotation')
    nameString='';
    if isfield(model.annotation,'familyName')
        if ~isempty(model.annotation.familyName)
            nameString=['<vCard:Family>' xmlEscape(model.annotation.familyName) '</vCard:Family>'];
        end
    end
    if isfield(model.annotation,'givenName')
        if ~isempty(model.annotation.givenName)
            nameString=[nameString '<vCard:Given>' xmlEscape(model.annotation.givenName) '</vCard:Given>'];
        end
    end
    email='';
    if isfield(model.annotation,'email')
        if ~isempty(model.annotation.email)
            email=['<vCard:EMAIL>' xmlEscape(model.annotation.email) '</vCard:EMAIL>'];
        end
    end
    org='';
    if isfield(model.annotation,'organization')
        if ~isempty(model.annotation.organization)
            org=['<vCard:ORG rdf:parseType="Resource"><vCard:Orgname>' xmlEscape(model.annotation.organization) '</vCard:Orgname></vCard:ORG>'];
        end
    end
    if ~isempty(nameString) || ~isempty(email) || ~isempty(org) % Only fill .annotation if ownership data is provided
        modelSBML.annotation=['<annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#meta_' xmlEscape(model.id) '">'];
        modelSBML.annotation=[modelSBML.annotation '<dc:creator><rdf:Bag><rdf:li rdf:parseType="Resource">'];
        if ~isempty(nameString)
            modelSBML.annotation=[modelSBML.annotation '<vCard:N rdf:parseType="Resource">' nameString '</vCard:N>'];
        end
        modelSBML.annotation=[modelSBML.annotation email org '</rdf:li></rdf:Bag></dc:creator>'];
        modelSBML.annotation=[modelSBML.annotation '<dcterms:created rdf:parseType="Resource">'...
            '<dcterms:W3CDTF>' datestr(now,'yyyy-mm-ddTHH:MM:SSZ') '</dcterms:W3CDTF></dcterms:created><dcterms:modified rdf:parseType="Resource">'...
            '<dcterms:W3CDTF>' datestr(now,'yyyy-mm-ddTHH:MM:SSZ') '</dcterms:W3CDTF></dcterms:modified>'];
        if isfield(model.annotation,'taxonomy')
            modelSBML.annotation=[modelSBML.annotation '<bqbiol:is><rdf:Bag><rdf:li rdf:resource="https://identifiers.org/taxonomy/' regexprep(model.annotation.taxonomy,'taxonomy/','') '"/></rdf:Bag></bqbiol:is>'];
        end
        modelSBML.annotation=[modelSBML.annotation '</rdf:Description></rdf:RDF></annotation>'];
    end
end

%The first compartment, species, gene product and reaction get the values that all share,
%and are then copied, before the values of each are filled in
for i=1:numel(model.comps)
    %Add the default values, as these will be the same in all entries
    if i==1
        if isfield(modelSBML.compartment, 'sboTerm')
            modelSBML.compartment(i).sboTerm=290;
        end
        if isfield(modelSBML.compartment, 'spatialDimensions')
            modelSBML.compartment(i).spatialDimensions=3;
        end
        if isfield(modelSBML.compartment, 'size')
            modelSBML.compartment(i).size=1;
        end
        if isfield(modelSBML.compartment, 'constant')
            modelSBML.compartment(i).constant=1;
        end
        if isfield(modelSBML.compartment, 'isSetSize')
            modelSBML.compartment(i).isSetSize=1;
        end
        if isfield(modelSBML.compartment, 'isSetSpatialDimensions')
            modelSBML.compartment(i).isSetSpatialDimensions=1;
        end
        modelSBML.compartment=repmat(modelSBML.compartment,1,numel(model.comps));
    end

    if isfield(modelSBML.compartment,'metaid')
        modelSBML.compartment(i).metaid=model.comps{i};
    end
    %Prepare Miriam strings
    if ~isempty(model.compMiriams{i})
        [sboTerm,model.compMiriams{i}] = extractSBO(model.compMiriams{i});
        if ~isempty(sboTerm)
            modelSBML.compartment(i).sboTerm=sboTerm;
        end
    end
    if ~isempty(model.compMiriams{i}) && isfield(modelSBML.compartment(i),'annotation')
        modelSBML.compartment(i).annotation=rdfAnnotationHeader(model.comps{i});
        modelSBML.compartment(i).annotation=[modelSBML.compartment(i).annotation '<bqbiol:is><rdf:Bag>'];
        modelSBML.compartment(i).annotation=[modelSBML.compartment(i).annotation getMiriam(model.compMiriams{i}) '</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation>'];
    end
    if isfield(modelSBML.compartment, 'name')
        modelSBML.compartment(i).name=model.compNames{i};
    end
    if isfield(modelSBML.compartment, 'id')
        modelSBML.compartment(i).id=model.comps{i};
    end

end

%Begin writing species
for i=1:numel(model.mets)
    %Add the default values, as these will be the same in all entries
    if i==1
        if isfield(modelSBML.species, 'sboTerm')
            modelSBML.species(i).sboTerm=247;
        end
        if isfield(modelSBML.species, 'initialAmount')
            modelSBML.species(i).initialAmount=1;
        end
        if isfield(modelSBML.species, 'initialConcentration')
            modelSBML.species(i).initialConcentration=0;
        end
        if isfield(modelSBML.species, 'isSetInitialAmount')
            modelSBML.species(i).isSetInitialAmount=1;
        end
        if isfield(modelSBML.species, 'isSetInitialConcentration')
            modelSBML.species(i).isSetInitialConcentration=1;
        end
        modelSBML.species=repmat(modelSBML.species,1,numel(model.mets));
    end

    if isfield(modelSBML.species,'metaid')
        modelSBML.species(i).metaid=model.mets{i};
    end
    if isfield(modelSBML.species, 'name')
        modelSBML.species(i).name=model.metNames{i};
    end
    if isfield(modelSBML.species, 'id')
        modelSBML.species(i).id=model.mets{i};
    end
    if isfield(modelSBML.species, 'compartment')
        modelSBML.species(i).compartment=model.comps{model.metComps(i)};
    end
    if isfield(model,'unconstrained')
        if model.unconstrained(i)
            modelSBML.species(i).boundaryCondition=1;
        end
    end
    if isfield(modelSBML.species, 'fbc_charge') && isfield(model,'metCharges')
        if ~isnan(model.metCharges(i))
            modelSBML.species(i).fbc_charge=model.metCharges(i);
            modelSBML.species(i).isSetfbc_charge=1;
        else
            modelSBML.species(i).isSetfbc_charge=0;
        end
    end
    if ~isempty(model.metMiriams{i})
        [sboTerm,model.metMiriams{i}] = extractSBO(model.metMiriams{i});
        if ~isempty(sboTerm)
            modelSBML.species(i).sboTerm=sboTerm;
        end
    end
    %The formula is that of the model: the one in an InChI is for the neutral molecule
    if ~isempty(model.metFormulas{i})
        modelSBML.species(i).fbc_chemicalFormula=model.metFormulas{i};
    end
    if ~isempty(model.metMiriams{i}) || ~isempty(model.inchis{i})
        annotation=[rdfAnnotationHeader(model.mets{i}) '<bqbiol:is><rdf:Bag>'];
        if ~isempty(model.metMiriams{i})
            annotation=[annotation getMiriam(model.metMiriams{i})]; %#ok<AGROW>
        end
        if ~isempty(model.inchis{i})
            annotation=[annotation '<rdf:li rdf:resource="https://identifiers.org/inchi/InChI=' xmlEscape(regexprep(model.inchis{i},'^InChI=','')) '"/>']; %#ok<AGROW>
        end
        modelSBML.species(i).annotation=[annotation '</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation>'];
    end
    if isfield(modelSBML.species,'notes') && isfield(model,'metDeltaG') && ~isnan(model.metDeltaG(i))
        % Key and format match exportModel's own rxnDeltaG handling and
        % raven-toolbox's SBML notes convention -- see RAVEN#724. num2str's
        % default precision, same as Confidence Level above: deltaG values
        % are thermodynamic estimates, not measured to machine precision.
        modelSBML.species(i).notes=['<notes><body xmlns="http://www.w3.org/1999/xhtml"><p>deltaG: ' num2str(model.metDeltaG(i)) '</p></body></notes>'];
    end
end

if isfield(model,'genes')
    for i=1:numel(model.genes)
        %Add the default values, as these will be the same in all entries
        if i==1
            if isfield(modelSBML.fbc_geneProduct, 'sboTerm')
                modelSBML.fbc_geneProduct(i).sboTerm=243;
            end
            modelSBML.fbc_geneProduct=repmat(modelSBML.fbc_geneProduct,1,numel(model.genes));
        end

        if isfield(modelSBML.fbc_geneProduct,'metaid')
            modelSBML.fbc_geneProduct(i).metaid=model.genes{i};
        end
        if ~isempty(model.geneMiriams{i})
            [sboTerm,model.geneMiriams{i}] = extractSBO(model.geneMiriams{i});
            if ~isempty(sboTerm)
                modelSBML.fbc_geneProduct(i).sboTerm=sboTerm;
            end
        end
        if ~isempty(model.geneMiriams{i}) && isfield(modelSBML.fbc_geneProduct(i),'annotation')
            modelSBML.fbc_geneProduct(i).annotation=rdfAnnotationHeader(model.genes{i});
            modelSBML.fbc_geneProduct(i).annotation=[modelSBML.fbc_geneProduct(i).annotation '<bqbiol:is><rdf:Bag>'];
            modelSBML.fbc_geneProduct(i).annotation=[modelSBML.fbc_geneProduct(i).annotation getMiriam(model.geneMiriams{i}) '</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation>'];
        end
        if isfield(modelSBML.fbc_geneProduct, 'fbc_id')
            modelSBML.fbc_geneProduct(i).fbc_id=model.genes{i};
        end
        if isfield(modelSBML.fbc_geneProduct, 'fbc_label') && isfield(model,'geneShortNames')
            if isempty(model.geneShortNames{i})
                modelSBML.fbc_geneProduct(i).fbc_label=model.genes{i};
            else
                modelSBML.fbc_geneProduct(i).fbc_label=model.geneShortNames{i};
            end
        end
        if isfield(modelSBML.fbc_geneProduct, 'fbc_name') && isfield(model,'proteins')
            if ~isempty(model.proteins{i})
                modelSBML.fbc_geneProduct(i).fbc_name=model.proteins{i};
            end
        end
    end
end

%Generate a list of unique fbc_bound names
[listUniqueValues,~,valueIndex]=unique([model.lb(:); model.ub(:)]);
listUniqueNames=cell(numel(listUniqueValues),1);
for i=1:length(listUniqueValues)
    listUniqueNames{i}=['FB',num2str(i),'N',num2str(abs(round(listUniqueValues(i))))]; % create unique flux bound IDs.
end
totalNames=listUniqueNames(valueIndex);

for i=1:length(listUniqueNames)
    %Add the default values, as these will be the same in all entries
    if i==1
        if isfield(modelSBML.parameter, 'constant')
            modelSBML.parameter(i).constant=1;
        end
        if isfield(modelSBML.parameter, 'isSetValue')
            modelSBML.parameter(i).isSetValue=1;
        end
    end
    %Copy the default values to the next index as long as it is not the
    %last one
    if i<numel(listUniqueNames)
        modelSBML.parameter(i+1)=modelSBML.parameter(i);
    end
    modelSBML.parameter(i).id=listUniqueNames{i};
    modelSBML.parameter(i).value=listUniqueValues(i);
end

for i=1:numel(model.rxns)
    %Add the default values, as these will be the same in all entries
    if i==1
        if isfield(modelSBML.reaction, 'sboTerm')
            modelSBML.reaction(i).sboTerm=176;
        end
        if isfield(modelSBML.reaction, 'isSetFast')
            modelSBML.reaction(i).isSetFast=1;
        end
        reactantTemplate=modelSBML.reaction.reactant;
        productTemplate=modelSBML.reaction.product;
        modelSBML.reaction=repmat(modelSBML.reaction,1,numel(model.rxns));
    end

    if isfield(modelSBML.reaction,'metaid')
        modelSBML.reaction(i).metaid=model.rxns{i};
    end

    %Export notes information
    if (~isnan(model.rxnConfidenceScores(i)) || ~isempty(model.rxnReferences{i}) || ~isempty(model.rxnNotes{i}) || ~isnan(model.rxnDeltaG(i)))
        modelSBML.reaction(i).notes='<notes><body xmlns="http://www.w3.org/1999/xhtml">';
        if ~isnan(model.rxnConfidenceScores(i))
            modelSBML.reaction(i).notes=[modelSBML.reaction(i).notes '<p>Confidence Level: ' num2str(model.rxnConfidenceScores(i)) '</p>'];
        end
        if ~isempty(model.rxnReferences{i})
            modelSBML.reaction(i).notes=[modelSBML.reaction(i).notes '<p>AUTHORS: ' xmlEscape(model.rxnReferences{i}) '</p>'];
        end
        if ~isempty(model.rxnNotes{i})
            modelSBML.reaction(i).notes=[modelSBML.reaction(i).notes '<p>NOTES: ' xmlEscape(model.rxnNotes{i}) '</p>'];
        end
        if ~isnan(model.rxnDeltaG(i))
            % Key and format match how raven-toolbox writes
            % model.notes["deltaG"] into the same cobra-native <notes>
            % block -- see RAVEN#724. num2str's default precision, same as
            % Confidence Level above: deltaG values are thermodynamic
            % estimates, not measured to machine precision.
            modelSBML.reaction(i).notes=[modelSBML.reaction(i).notes '<p>deltaG: ' num2str(model.rxnDeltaG(i)) '</p>'];
        end
        modelSBML.reaction(i).notes=[modelSBML.reaction(i).notes '</body></notes>'];
    end

    % Export SBO terms from rxnMiriams
    if ~isempty(model.rxnMiriams{i})
        [sboTerm,model.rxnMiriams{i}] = extractSBO(model.rxnMiriams{i});
        if ~isempty(sboTerm)
            modelSBML.reaction(i).sboTerm=sboTerm;
        end
    end

    %Export annotation information from rxnMiriams
    if (~isempty(model.rxnMiriams{i}) && isfield(modelSBML.reaction(i),'annotation')) || ~isempty(model.eccodes{i})
        modelSBML.reaction(i).annotation=rdfAnnotationHeader(model.rxns{i});
        modelSBML.reaction(i).annotation=[modelSBML.reaction(i).annotation '<bqbiol:is><rdf:Bag>'];
        if ~isempty(model.eccodes{i})
            eccodes=regexp(model.eccodes{i},';','split');
            for j=1:numel(eccodes)
                modelSBML.reaction(i).annotation=[modelSBML.reaction(i).annotation  '<rdf:li rdf:resource="https://identifiers.org/ec-code/' xmlEscape(regexprep(eccodes{j},'ec-code/|EC','')) '"/>'];
            end
        end
        modelSBML.reaction(i).annotation=[modelSBML.reaction(i).annotation getMiriam(model.rxnMiriams{i}) '</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation>'];
    end

    if isfield(modelSBML.reaction, 'name')
        modelSBML.reaction(i).name=model.rxnNames{i};
    end
    if isfield(modelSBML.reaction, 'id')
        modelSBML.reaction(i).id=model.rxns{i};
    end

    %Add the information about reactants and products
    metIndex=find(model.S(:,i));
    coefficients=full(model.S(metIndex,i));
    isReactant=coefficients<0;
    modelSBML.reaction(i).reactant=speciesReferences(reactantTemplate,model.mets(metIndex(isReactant)),-coefficients(isReactant));
    modelSBML.reaction(i).product=speciesReferences(productTemplate,model.mets(metIndex(~isReactant)),coefficients(~isReactant));
    %Export reversibility information. Reactions are irreversible by
    %default
    if model.rev(i)==1
        modelSBML.reaction(i).reversible=1;
    end
    if isfield(model, 'rxnComps') && ~isnan(model.rxnComps(i))
        modelSBML.reaction(i).compartment=model.comps{model.rxnComps(i)};
    end
    if isfield(model, 'grRules')
        modelSBML.reaction(i).fbc_geneProductAssociation.fbc_association.fbc_association=model.grRules{i};
    end
    modelSBML.reaction(i).fbc_lowerFluxBound=totalNames{i};
    modelSBML.reaction(i).fbc_upperFluxBound=totalNames{length(model.lb)+i};
end

%Prepare subSystems
if modelHasSubsystems
    modelSBML.groups_group.groups_kind = 'partonomy';
    modelSBML.groups_group.sboTerm     = 633;
    grpTemplate = modelSBML.groups_group;

    % Group: unique subsystems and members per subsystem
    [subSystems, ~, g] = unique(subSystemNames, 'stable');     % stable preserves first appearance
    membersIdx = accumarray(g, subSystemRxns, [], @(v){v});    % cell: one vector of r-idx per group
    nSubs = numel(subSystems);

    % Preallocate and build SBML groups
    modelSBML.groups_group(1:nSubs) = grpTemplate;
    groupIDs = "group" + (1:nSubs);

    if isfield(grpTemplate,'groups_member')
        memTemplate = grpTemplate.groups_member;
    else
        memTemplate = struct('groups_idRef','');
    end

    for i = 1:nSubs
        rIdx       = membersIdx{i};
        groupRXNs  = model.rxns(rIdx);
        cgroup     = grpTemplate;

        % Preallocate and fill members
        nM = numel(groupRXNs);
        if nM > 0
            cgroup.groups_member(1:nM) = memTemplate;
            [cgroup.groups_member.groups_idRef] = deal(groupRXNs{:});
        else
            cgroup.groups_member = repmat(memTemplate, 0, 1);
        end

        cgroup.groups_id   = char(groupIDs(i));     % keep as char for SBML compatibility
        cgroup.groups_name = subSystems{i};
        modelSBML.groups_group(i) = cgroup;
    end
end


%Prepare fbc_objective subfield

modelSBML.fbc_objective.fbc_type='maximize';
modelSBML.fbc_objective.fbc_id='obj';
modelSBML.fbc_activeObjective='obj';

ind=find(model.c);

if isempty(ind)
    modelSBML.fbc_objective.fbc_fluxObjective.fbc_coefficient=0;
else
    %One objective with a term per reaction. libSBML ends the MATLAB session if a struct
    %array has elements with unset fields, so each term is a copy of the complete template
    terms=repmat(modelSBML.fbc_objective.fbc_fluxObjective,1,numel(ind));
    for i=1:numel(ind)
        terms(i).fbc_reaction=model.rxns{ind(i)};
        terms(i).fbc_coefficient=full(model.c(ind(i)));
        terms(i).isSetfbc_coefficient=1;
    end
    modelSBML.fbc_objective.fbc_fluxObjective=terms;
end

fbcStr=['http://www.sbml.org/sbml/level', num2str(sbmlLevel), '/version', num2str(sbmlVersion), '/fbc/version',num2str(sbmlPackageVersions(1))];
if modelHasSubsystems
    groupStr=['http://www.sbml.org/sbml/level', num2str(sbmlLevel), '/version', num2str(sbmlVersion), '/groups/version',num2str(sbmlPackageVersions(2))];
    modelSBML.namespaces=struct('prefix',{'','fbc','groups'},...
        'uri',{['http://www.sbml.org/sbml/level', num2str(sbmlLevel), '/version', num2str(sbmlVersion), '/core'],...
        fbcStr,groupStr});
else
    modelSBML.namespaces=struct('prefix',{'','fbc'},...
        'uri',{['http://www.sbml.org/sbml/level', num2str(sbmlLevel), '/version', num2str(sbmlVersion), '/core'],...
        fbcStr});
end

if sbmlPackageVersions(1) == 2
    modelSBML.fbc_strict=1;
    modelSBML.isSetfbc_strict = 1;
end

modelSBML.rule=[];
modelSBML.constraint=[];

fileName=checkFileExistence(fileName,1,true,false);

raven_sbml.OutputSBML(modelSBML,fileName,1,0,[1,0]);
end


function modelSBML=getSBMLStructure(sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions)
%Returns the blank SBML model structure by using appropriate libSBML
%functions. This creates structure by considering three levels

sbmlFieldNames=raven_sbml.getStructureFieldnames('model',sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
sbmlDefaultValues=raven_sbml.getDefaultValues('model',sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);

for i=1:numel(sbmlFieldNames)
    modelSBML.(sbmlFieldNames{1,i})=sbmlDefaultValues{1,i};
    sbmlSubfieldNames=raven_sbml.getStructureFieldnames(sbmlFieldNames{1,i},sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
    sbmlSubfieldValues=raven_sbml.getDefaultValues(sbmlFieldNames{1,i},sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
    if ~strcmp(sbmlFieldNames{1,i},'event') && ~strcmp(sbmlFieldNames{1,i},'functionDefinition') && ~strcmp(sbmlFieldNames{1,i},'initialAssignment')
        for j=1:numel(sbmlSubfieldNames)
            modelSBML.(sbmlFieldNames{1,i}).(sbmlSubfieldNames{1,j})=sbmlSubfieldValues{1,j};
            sbmlSubsubfieldNames=raven_sbml.getStructureFieldnames(sbmlSubfieldNames{1,j},sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
            sbmlSubsubfieldValues=raven_sbml.getDefaultValues(sbmlSubfieldNames{1,j},sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
            if ~strcmp(sbmlSubfieldNames{1,j},'modifier') && ~strcmp(sbmlSubfieldNames{1,j},'kineticLaw')
                for k=1:numel(sbmlSubsubfieldNames)
                    %"compartment" and "species" fields are not supposed to
                    %have their standalone structures if they are subfields
                    %or subsubfields
                    if ~strcmp(sbmlSubfieldNames{1,j},'compartment') && ~strcmp(sbmlSubfieldNames{1,j},'species')
                        modelSBML.(sbmlFieldNames{1,i}).(sbmlSubfieldNames{1,j}).(sbmlSubsubfieldNames{1,k})=sbmlSubsubfieldValues{1,k};
                    end
                    %If it is fbc_association in the third level, we need
                    %to establish the fourth level, since libSBML requires
                    %it
                    if strcmp(sbmlSubsubfieldNames{1,k},'fbc_association')
                        fbc_associationFieldNames=raven_sbml.getStructureFieldnames('fbc_association',sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
                        fbc_associationFieldValues=raven_sbml.getDefaultValues('fbc_association',sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
                        for l=1:numel(fbc_associationFieldNames)
                            modelSBML.(sbmlFieldNames{1,i}).(sbmlSubfieldNames{1,j}).(sbmlSubsubfieldNames{1,k}).(fbc_associationFieldNames{1,l})=fbc_associationFieldValues{1,l};
                        end
                    end
                end
            end
        end
    end
    if ~isstruct(modelSBML.(sbmlFieldNames{1,i}))
        modelSBML.(sbmlFieldNames{1,i})=sbmlDefaultValues{1,i};
    end
end

modelSBML.unitDefinition.id='mmol_per_gDW_per_hr';

unitFieldNames=raven_sbml.getStructureFieldnames('unit',sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);
unitDefaultValues=raven_sbml.getDefaultValues('unit',sbmlLevel,sbmlVersion,sbmlPackages,sbmlPackageVersions);

kinds={'mole','gram','second'};
exponents=[1 -1 -1];
scales=[-3 0 0];
multipliers=[1 1 1*60*60];

for i=1:numel(unitFieldNames)
    modelSBML.unitDefinition.unit(1).(unitFieldNames{1,i})=unitDefaultValues{1,i};
    for j=1:3
        modelSBML.unitDefinition.unit(j).(unitFieldNames{1,i})=unitDefaultValues{1,i};
        if strcmp(unitFieldNames{1,i},'kind')
            modelSBML.unitDefinition.unit(j).(unitFieldNames{1,i})=kinds{j};
        elseif strcmp(unitFieldNames{1,i},'exponent')
            modelSBML.unitDefinition.unit(j).(unitFieldNames{1,i})=exponents(j);
        elseif strcmp(unitFieldNames{1,i},'scale')
            modelSBML.unitDefinition.unit(j).(unitFieldNames{1,i})=scales(j);
        elseif strcmp(unitFieldNames{1,i},'multiplier')
            modelSBML.unitDefinition.unit(j).(unitFieldNames{1,i})=multipliers(j);
        end
    end
end
end

function [sboTerm,miriam]=extractSBO(miriam)
%Extracts an SBO term from a miriam structure, if present. Returns the
%parsed SBO term as a number (or [] if no "sbo" entry exists) and the
%miriam structure with the SBO entry removed, so that it is not duplicated
%in the "annotation" field later on.

sboTerm=[];
[~,sbo_ind] = ismember('sbo',miriam.name);
if sbo_ind > 0
    sboTerm=str2double(regexprep(miriam.value{sbo_ind},'SBO:','','ignorecase'));
    miriam.name(sbo_ind) = [];
    miriam.value(sbo_ind) = [];
end
end

function hdr=rdfAnnotationHeader(metaid)
%Returns the RDF/XML annotation header string with the given meta id
%interpolated. Used as the common boilerplate for compartment, species,
%gene and reaction annotations.

hdr=['<annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#meta_' metaid '">'];
end

function miriamString=getMiriam(miriamStruct)
%Returns a string with list elements for a miriam structure ("<rdf:li
%rdf:resource="https://identifiers.org/go/GO:0005739"/>" for example). This
%is just to speed up things since this is done many times during the
%exporting

miriamString='';
if isfield(miriamStruct,'name')
    for i=1:numel(miriamStruct.name)
        miriamString=[miriamString '<rdf:li rdf:resource="https://identifiers.org/' xmlEscape(miriamStruct.name{i}) '/' xmlEscape(miriamStruct.value{i}) '"/>'];
    end
end
end

function references=speciesReferences(template,mets,coefficients)
%The species references of the reactants or products of one reaction. libSBML takes an
%empty text for a reaction side without metabolites

if isempty(mets)
    references='';
    return
end
references=repmat(template,1,numel(mets));
for j=1:numel(mets)
    references(j).species=mets{j};
    references(j).stoichiometry=coefficients(j);
    references(j).isSetStoichiometry=1;
    references(j).constant=1;
end
end

function [names,rxnIndex]=listSubsystems(model)
%All non-empty subsystem names, and the index of the reaction each belongs to

names=cell(0,1);
rxnIndex=zeros(0,1);
if ~isfield(model,'subSystems') || isempty(model.subSystems)
    return
end
subSystems=model.subSystems(:);
isText=~cellfun(@iscell,subSystems);
subSystems(isText)=cellfun(@(x) {char(x)},subSystems(isText),'UniformOutput',false);
subSystems=cellfun(@(x) reshape(cellfun(@char,x,'UniformOutput',false),[],1),subSystems,'UniformOutput',false);
rxnIndex=repelem((1:numel(subSystems))',cellfun(@numel,subSystems));
names=vertcat(names,subSystems{:});
hasName=~cellfun(@isempty,names);
names=names(hasName);
rxnIndex=rxnIndex(hasName);
end
