function [outModel, addedRxns, failedTasks]=fitTasks(model,refModel,inputFile,varargin)
% fitTasks  Fill gaps in a model so it can perform a list of tasks.
%
% Fills gaps in a model by including reactions from a reference model, so
% that the resulting model can perform all the tasks in a task list. The
% tasks are gap-filled one at a time in list order, and the reactions added
% for one task are kept for the following tasks. The order of the tasks can
% therefore influence the result.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% refModel : struct
%     reference model from which to include reactions.
% inputFile : char, optional
%     a task list in Excel format. See the function parseTaskList for
%     details. Optional if taskStructure is supplied.
%
% Name-Value Arguments
% --------------------
% printOutput : logical
%     true if the results of the test should be displayed (default true).
% rxnScores : double
%     scores for each of the reactions in the reference model. Only
%     negative scores are allowed. The solver maximises the sum of the
%     scores of the included reactions (default is -1 for all reactions).
% taskStructure : struct
%     structure with the tasks, as returned by parseTaskList. If supplied,
%     inputFile is ignored.
% params : struct
%     solver parameters, passed to the gap-filling function and from there to
%     optimizeProb for each per-task MILP (default []).
% gapFillMode : char
%     which gap-filling function to use (default 'merge'):
%
%     - 'merge' : refModel holds only the candidate reactions, and fillGaps
%       merges it with the model for every task.
%     - 'preMerged' : refModel already contains the model's own reactions,
%       so no merge is needed per task. The task constraints are written
%       into refModel as well, and ftINITFillGaps does the gap-filling. The
%       added reactions have their equation and bounds only.
% verbose : logical
%     true to show the MILP progression. Only read when gapFillMode is
%     'preMerged' (default false).
% resolveTies : logical
%     true to fix the degenerate optimum of the gap-fill MILP to a canonical
%     answer, which otherwise depends on the solver Seed. Only read when
%     gapFillMode is 'preMerged'. See resolveTies of ftINITFillGaps
%     (default false).
%
% Returns
% -------
% outModel : struct
%     model structure with reactions added to perform the tasks.
% addedRxns : logical
%     MxN matrix with the added reactions (M) from refModel for each task
%     (N). An element is true if the corresponding reaction is added in
%     the corresponding task. Failed tasks and SHOULD FAIL tasks are
%     ignored.
% failedTasks : logical
%     Nx1, true for each task that could not be gap-filled, either because
%     no feasible solution exists using the reference model or because the
%     attempt raised an error, or because a task input or output is in
%     neither model. Such tasks add no reactions, and the same
%     holds for tasks that are feasible without gap-filling.
%
% Examples
% --------
%     [outModel, addedRxns, failedTasks]=fitTasks(model,refModel,inputFile,...
%         'printOutput',false,'rxnScores',rxnScores,'params',params);

p=parseRAVENargs(varargin, {'printOutput',true; ...
    'rxnScores',[]; ...
    'taskStructure',[]; ...
    'params',[]; ...
    'gapFillMode','merge'; ...
    'verbose',false; ...
    'resolveTies',false});
printOutput=p.printOutput;
rxnScores=p.rxnScores;
taskStructure=p.taskStructure;
params=p.params;
gapFillMode=p.gapFillMode;
verbose=p.verbose;
resolveTies=p.resolveTies;

if isempty(gapFillMode)
    gapFillMode='merge';
end
gapFillMode=lower(char(gapFillMode));
if ~ismember(gapFillMode,{'merge','premerged'})
    EM='Valid options for gapFillMode are "merge" or "preMerged"';
    error('RAVEN:badInput', '%s', EM);
end
preMerged=strcmp(gapFillMode,'premerged');

if isempty(rxnScores)
    rxnScores=ones(numel(refModel.rxns),1)*-1;
end

if isempty(taskStructure) && ~isfile(inputFile)
    error('Task file %s cannot be found',string(inputFile));
end

if strcmpi(model.id,refModel.id)
    fprintf('NOTE: The model and reference model have the same IDs. The ID for the reference model was set to "refModel" in order to keep track of the origin of reactions.\n');
    refModel.id='refModel';
end

if any(rxnScores>=0)
    EM='Only negative values are allowed in rxnScores';
    error('RAVEN:badInput', '%s', EM);
end

%Prepare the input models a little
model.b=zeros(numel(model.mets),2);
modelMets=upper(strcat(model.metNames,'[',model.comps(model.metComps),']'));
%This is the mets in the reference model. Used if the tasks involve
%metabolites that do not exist in the model
largeModelMets=upper(strcat(refModel.metNames,'[',refModel.comps(refModel.metComps),']'));

if ~isfield(model,'unconstrained')
    EM='Exchange metabolites should normally not be removed from the model when using checkTasks. Inputs and outputs are defined in the task file instead. Use importModel(file,false) to import a model with exchange metabolites remaining';
    warning('RAVEN:warning', '%s', EM);
end

if isempty(taskStructure)
    taskStructure=parseTaskList(inputFile);
end

tModel=model;
addedRxns=false(numel(refModel.rxns),numel(taskStructure));
failedTasks=false(numel(taskStructure),1);
supressWarnings=false;
nAdded=0;
for i=1:numel(taskStructure)
    if ~taskStructure(i).shouldFail
        taskLabel=['"[' taskStructure(i).id '] ' taskStructure(i).description '"'];
        %A metabolite that is in neither model makes the task fail, as in
        %checkTasks
        taskMets=upper([taskStructure(i).inputs(:);taskStructure(i).outputs(:)]);
        unknownMets=taskMets(~ismember(taskMets,[modelMets;largeModelMets;{'ALLMETS'}]) & ~contains(taskMets,'ALLMETSIN'));
        if ~isempty(unknownMets)
            warning('RAVEN:warning', '%s', ravenList([taskLabel ' could not be performed. These inputs or outputs are in neither model:'],unknownMets));
            failedTasks(i)=true;
            continue;
        end
        %The scores follow the reference model, and are extended when the
        %task adds reactions.
        tRefModel=refModel;
        if preMerged
            tRxnScores=rxnScores;
        end
        %Set the inputs
        if ~isempty(taskStructure(i).inputs)
            [I, J]=ismember(upper(taskStructure(i).inputs),modelMets);
            K=ismember(upper(taskStructure(i).inputs),'ALLMETS');
            L=~cellfun('isempty',strfind(upper(taskStructure(i).inputs),'ALLMETSIN'));
            %Check that all metabolites are either real metabolites or
            %ALLMETS/ALLMETSIN
            goodMets=I|K|L;
            if ~all(goodMets)
                %Add the inputs that only the reference model has, both to the
                %base model and to the model used in the current task
                newMets=upper(taskStructure(i).inputs(~goodMets));
                [~, metMatch]=ismember(newMets,largeModelMets);
                model=addRefMets(model,refModel,metMatch);
                tModel=addRefMets(tModel,refModel,metMatch);
                modelMets=[modelMets;newMets(:)];
                
                %By now the indexes might be getting a bit confusing, but
                %this is to update the indexes of the "real" metabolites to
                %point to the newly added ones
                I(~goodMets)=true; %All the bad ones are fixed at this stage
                J(~goodMets)=numel(modelMets)-numel(metMatch)+1:numel(modelMets);
            end
            if numel(J(I))~=numel(unique(J(I)))
                EM=['The constraints on some input(s) in "[' taskStructure(i).id '] ' taskStructure(i).description '" are defined more than one time'];
                error('RAVEN:badInput', '%s', EM);
            end
            %Check if ALLMETS is the first metabolite. Otherwise print a
            %warning since it will write over any other constraints that
            %are set
            if any(K) && K(1)==0
                EM=['ALLMETS is used as an input in "[' taskStructure(i).id '] ' taskStructure(i).description '" but it it not the first metabolite in the list. Constraints defined for the metabolites before it will be over-written'];
                warning('RAVEN:warning', '%s', EM);
            end
            tModel=applyTaskInputBounds(tModel,I,J,K,L,taskStructure(i),taskLabel);
            if preMerged
                [I2, J2]=ismember(upper(taskStructure(i).inputs),largeModelMets);
                tRefModel=applyTaskInputBounds(tRefModel,I2,J2,K,L,taskStructure(i),taskLabel);
            end
        end
        %Set the outputs
        if ~isempty(taskStructure(i).outputs)
            [I, J]=ismember(upper(taskStructure(i).outputs),modelMets);
            K=ismember(upper(taskStructure(i).outputs),'ALLMETS');
            L=~cellfun('isempty',strfind(upper(taskStructure(i).outputs),'ALLMETSIN'));
            %Check that all metabolites are either real metabolites or
            %ALLMETS/ALLMETSIN
            goodMets=I|K|L;
            if ~all(goodMets)
                %Add the outputs that only the reference model has, both to the
                %base model and to the model used in the current task
                newMets=upper(taskStructure(i).outputs(~goodMets));
                [~, metMatch]=ismember(newMets,largeModelMets);
                model=addRefMets(model,refModel,metMatch);
                tModel=addRefMets(tModel,refModel,metMatch);
                modelMets=[modelMets;newMets(:)];
                
                %By now the indexes might be getting a bit confusing, but
                %this is to update the indexes of the "real" metabolites to
                %point to the newly added ones
                I(~goodMets)=true; %All the bad ones are fixed at this stage
                J(~goodMets)=numel(modelMets)-numel(metMatch)+1:numel(modelMets);
            end
            if numel(J(I))~=numel(unique(J(I)))
                EM=['The constraints on some output(s) in "[' taskStructure(i).id '] ' taskStructure(i).description '" are defined more than one time'];
                error('RAVEN:badInput', '%s', EM);
            end
            %Check if ALLMETS is the first metabolite. Otherwise print a
            %warning since it will write over any other constraints that
            %are set
            if any(K) && K(1)==0
                EM=['ALLMETS is used as an output in "[' taskStructure(i).id '] ' taskStructure(i).description '" but it it not the first metabolite in the list. Constraints defined for the metabolites before it will be over-written'];
                warning('RAVEN:warning', '%s', EM);
            end
            tModel=applyTaskOutputBounds(tModel,I,J,K,L,taskStructure(i),taskLabel);
            if preMerged
                [I2, J2]=ismember(upper(taskStructure(i).outputs),largeModelMets);
                tRefModel=applyTaskOutputBounds(tRefModel,I2,J2,K,L,taskStructure(i),taskLabel);
            end
        end

        %Add new rxns
        if ~isempty(taskStructure(i).equations)
            rxn.equations=taskStructure(i).equations;
            rxn.lb=taskStructure(i).LBequ;
            rxn.ub=taskStructure(i).UBequ;
            % num2str on the whole column right-aligns every row to a
            % common width, embedding a leading space in "TEMPORARY_ 1"
            % once any id reaches two digits ("TEMPORARY_10"); format each
            % one independently instead.
            rxn.rxns=arrayfun(@(x) sprintf('TEMPORARY_%d',x), ...
                (1:numel(taskStructure(i).equations))', 'UniformOutput', false);
            %New metabolites are allowed, as in checkTasks
            tModel=addRxns(tModel,rxn,3,[],true);
            if preMerged
                tRefModel=addRxns(tRefModel,rxn,3,[],true);
                tRxnScores=[tRxnScores;zeros(numel(rxn.lb),1)];
            end
        end
        %Add changed bounds
        if ~isempty(taskStructure(i).changed)
            missing=~ismember(taskStructure(i).changed,[tModel.rxns;tRefModel.rxns]);
            if any(missing)
                warning('RAVEN:warning', '%s', ravenList([taskLabel ' changes the bounds of reactions that are in neither model. They are ignored:'],taskStructure(i).changed(missing)));
            end
            tModel=applyTaskRxnBounds(tModel,taskStructure(i));
            tRefModel=applyTaskRxnBounds(tRefModel,taskStructure(i));
            if ~preMerged
                %If the model has the reaction too, only its own copy has to
                %carry a flux that the task forces
                inBoth=ismember(tRefModel.rxns,intersect(taskStructure(i).changed,tModel.rxns));
                tRefModel.lb(inBoth)=min(tRefModel.lb(inBoth),0);
                tRefModel.ub(inBoth)=max(tRefModel.ub(inBoth),0);
            end
        end
        
        %Solve and print. Display a warning if the problem is not solveable
        sol=solveLP(tModel);
        if isempty(sol.x)
            %Only do gap-filling if it cannot be solved
            failed=false;
            try
                if preMerged
                    [newRxns, newModel, exitFlag]=ftINITFillGaps(tModel,model,tRefModel,false,supressWarnings,tRxnScores,params,verbose,resolveTies);
                else
                    [~, ~, newRxns, newModel, exitFlag]=fillGaps(tModel,tRefModel,false,true,supressWarnings,rxnScores,params);
                end
                if exitFlag==-1
                    %No set of reactions from the reference model makes the
                    %task feasible. Without this branch the task falls
                    %through and reports "Added 0 reaction(s)", which is the
                    %same thing an already-feasible task reports.
                    EM=[taskLabel ' could not be gap-filled: no feasible solution exists using the reference model'];
                    warning('RAVEN:warning', '%s', EM);
                    failed=true;
                elseif exitFlag==-2
                    EM=[taskLabel ' was aborted before reaching optimality. Consider increasing params.TimeLimit'];
                    warning('RAVEN:warning', '%s', EM);
                end
            catch e
                EM=[taskLabel ' could not be performed for any set of reactions: ' e.message];
                warning('RAVEN:warning', '%s', EM);
                failed=true;
            end
            if failed
                failedTasks(i)=true;
            end
            if failed==false
                if ~isempty(newRxns)
                    nAdded=nAdded+numel(newRxns);

                    if preMerged
                        %The reference model already contained the model, so
                        %newModel is the model plus the added reactions
                        model=newModel;
                    else
                        %Add the reactions to the base model. It is not correct
                        %to use newModel directly, as it may contain
                        %reactions/constraints that are specific to this task
                        merged=mergeModels({model,removeReactions(newModel,setdiff(newModel.rxns,newRxns),true,true)},'metNames',true);
                        merged.id=model.id;
                        if isfield(model,'name')
                            merged.name=model.name;
                        end
                        model=merged;
                    end

                    %Keep track of the added reactions. A reaction whose id
                    %is also in the model is renamed with the id of refModel
                    isRenamed=~ismember(newRxns,refModel.rxns);
                    refRxns=newRxns;
                    refRxns(isRenamed)=regexprep(newRxns(isRenamed),['_' regexptranslate('escape',refModel.id) '(_\d+)?$'],'');
                    addedRxns(ismember(refModel.rxns,refRxns),i)=true;
                end
                if printOutput==true
                    %Task id/description are arbitrary text and may
                    %contain "%"; print as literal data rather than as an
                    %fprintf format string.
                    fprintf('%s\n', ['[' taskStructure(i).id '] ' taskStructure(i).description ': Added ' num2str(numel(newRxns)) ' reaction(s), ' num2str(nAdded) ' reactions added in total']);
                end
            end
        else
            if printOutput==true
                fprintf('%s\n', ['[' taskStructure(i).id '] ' taskStructure(i).description ': Added 0 reaction(s), ' num2str(nAdded) ' reactions added in total']);
            end
        end
        supressWarnings=true;
        
        %Print the output if chosen
        if taskStructure(i).printFluxes && printOutput
            if ~isempty(sol.x)
                sol=solveLP(tModel,1);
                printFluxes(tModel,sol.x,false,10^-5,[],'%rxnID (%eqn):%flux\n');
                fprintf('\n');
            else
                %If the problem was not solveable then the gap-filled model
                %should be used
                if failed==false
                    if preMerged
                        %newModel has no task constraints: use the reference
                        %model without the reactions that were not added
                        newModel=tRefModel;
                        notInModel=~ismember(newModel.rxns,[tModel.rxns;newRxns]);
                        newModel.lb(notInModel)=0;
                        newModel.ub(notInModel)=0;
                    end
                    sol=solveLP(newModel,1);
                    printFluxes(newModel,sol.x,false,10^-5,[],'%rxnID (%eqn):%flux\n');
                    fprintf('\n');
                end
            end
        end
        
        tModel=model;
        %Since new mets are added by merging the new reactions and not only
        %from the task sheet
        modelMets=upper(strcat(model.metNames,'[',model.comps(model.metComps),']'));
    else
        EM=['"[' taskStructure(i).id '] ' taskStructure(i).description '" is set as SHOULD FAIL. Such tasks cannot be modelled using this approach and the task is therefore ignored'];
        warning('RAVEN:warning', '%s', EM);
    end
end
if size(model.b,2)>1
    model.b(:,2) = [];  % resume field b
end
outModel=model;
end

function m=addRefMets(m,refModel,metMatch)
%Add the metabolites with the indexes metMatch in refModel, and their
%compartments if the model does not have them
met.metNames=refModel.metNames(metMatch);
met.compartments=refModel.comps(refModel.metComps(metMatch));
newComps=setdiff(met.compartments,m.comps);
if ~isempty(newComps)
    [~,compMatch]=ismember(newComps,refModel.comps);
    m=extendModelFields(m,'comp',zeros(numel(newComps),1));
    newInd=numel(m.comps)-numel(newComps)+1:numel(m.comps);
    m.comps(newInd)=refModel.comps(compMatch);
    m.compNames(newInd)=refModel.compNames(compMatch);
end
m=addMets(m,met);
end

function m=applyTaskRxnBounds(m,task)
%Write the changed bounds of a task for the reactions that the model has. NaN
%leaves a bound unchanged. Both bounds are written before any check, since a
%lower bound can be above the old upper bound
[inModel,J]=ismember(task.changed(:),m.rxns);
setLb=inModel & ~isnan(task.LBrxn(:));
setUb=inModel & ~isnan(task.UBrxn(:));
m.lb(J(setLb))=task.LBrxn(setLb);
m.ub(J(setUb))=task.UBrxn(setUb);
end

function m=applyTaskInputBounds(m,I,J,K,L,task,taskLabel)
%Write a task's input constraints into the b field of one model. I and J
%are the ismember result of the task's input metabolites against that
%model's metabolite names; K and L flag ALLMETS and ALLMETSIN entries.

%If all metabolites should be added. Use the first match of ALLMETS, there
%should only be one, but still..
if any(K)
    m.b(:,1)=task.UBin(find(K,1))*-1;
end
%If metabolites in a specific compartment should be used
if any(L)
    L=find(L);
    for j=1:numel(L)
        %The compartment defined
        compartment=upper(task.inputs{L(j)}(11:end-1));
        %Check if it exists in the model
        C=find(ismember(upper(m.comps),compartment));
        if any(C)
            %Match to metabolites
            m.b(m.metComps==C,1)=task.UBin(L(j))*-1;
        else
            EM=['The compartment defined for ALLMETSIN in ' taskLabel ' does not exist'];
            error('RAVEN:badInput', '%s', EM);
        end
    end
end
%Then add the normal constraints
if any(J(I))
    m.b(J(I),1)=task.UBin(I)*-1;
    m.b(J(I),2)=task.LBin(I)*-1;
end
end

function m=applyTaskOutputBounds(m,I,J,K,L,task,taskLabel)
%Write a task's output constraints into the b field of one model, as
%applyTaskInputBounds does for the inputs.

%If all metabolites should be added. Use the first match of ALLMETS, there
%should only be one, but still..
if any(K)
    m.b(:,2)=task.UBout(find(K,1));
end
%If metabolites in a specific compartment should be used
if any(L)
    L=find(L);
    for j=1:numel(L)
        %The compartment defined
        compartment=upper(task.outputs{L(j)}(11:end-1));
        %Check if it exists in the model
        C=find(ismember(upper(m.comps),compartment));
        if any(C)
            %Match to metabolites
            m.b(m.metComps==C,2)=task.UBout(L(j));
        else
            EM=['The compartment defined for ALLMETSIN in ' taskLabel ' does not exist'];
            error('RAVEN:badInput', '%s', EM);
        end
    end
end
%Then add the normal constraints
if any(J(I))
    %Verify that IN and OUT bounds are consistent. Cannot require that a
    %metabolite is simultaneously input AND output at some nonzero flux.
    J = J(I);
    I = find(I);  % otherwise indexing becomes confusing
    nonzero_LBin = m.b(J,2) < 0;
    nonzero_LBout = task.LBout(I) > 0;
    if any(nonzero_LBin & nonzero_LBout)
        EM=['The IN LB and OUT LB in ' taskLabel ' cannot be nonzero for the same metabolite'];
        error('RAVEN:badInput', '%s', EM);
    end
    m.b(J(nonzero_LBout),1)=task.LBout(I(nonzero_LBout));
    m.b(J,2)=task.UBout(I);
end
end
