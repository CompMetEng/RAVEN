classdef tGapfilling < RavenTestCase
% tGapfilling  Tests for the gap-analysis and gap-filling functions in gapfilling/.

    methods (Test)

        function canExchangeConsumeReturnsLogical(testCase)
            out = canExchange(testCase.model, 'consume', testCase.model.mets(1:3));
            testCase.verifyClass(out, 'logical');
            testCase.verifyNumElements(out, 3);
        end

        function canExchangeProduceReturnsLogical(testCase)
            out = canExchange(testCase.model, 'produce', testCase.model.mets(1:3));
            testCase.verifyClass(out, 'logical');
            testCase.verifyNumElements(out, 3);
        end

        function fillGapsConnectsReactionsWithASmallFlux(testCase)
            % The uptake of 0.5 limits every flux to less than 1. A reaction is
            % connected or blocked whatever the size of the bounds.
            m = struct(); m.id = 'draft'; m.name = 'draft';
            m.rxns = {'IN'; 'R1'}; m.rxnNames = m.rxns; m.mets = {'a'; 'b'}; m.metNames = m.mets;
            m.metComps = [1; 1]; m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([1 -1; 0 1]); m.lb = [0; 0]; m.ub = [0.5; 1000]; m.rev = [0; 0]; m.c = [0; 0]; m.b = [0; 0];
            m.genes = {}; m.grRules = {''; ''}; m.rxnGeneMat = sparse(2,0);
            t = m; t.id = 'template'; t.rxns = {'IN2'; 'OUT'}; t.rxnNames = t.rxns;
            t.S = sparse([1 0; 0 -1]); t.ub = [0.5; 7];
            t = removeReactions(t, 'IN2', true);
            evalc('[newConnected, cannotConnect, added, filled] = fillGaps(m, {t});');
            testCase.verifyEqual(added, {'OUT'});
            testCase.verifyEqual(sort(newConnected(:)), {'IN'; 'R1'});
            testCase.verifyEmpty(cannotConnect);
            % The bounds of the model and of the template stay
            testCase.verifyEqual(filled.ub(strcmp(filled.rxns,'IN')), 0.5);
            testCase.verifyEqual(filled.ub(strcmp(filled.rxns,'OUT')), 7);
        end

        function gapFillFastLPKeepsReactionsWithASmallFlux(testCase)
            % R1 uses 0.01 of b, so T1 carries 1e-6 when the core reaction R1
            % carries epsilon (1e-4).
            m = struct(); m.id = 'draft'; m.name = 'draft';
            m.rxns = {'IN'; 'R1'; 'OUT'}; m.rxnNames = m.rxns; m.mets = {'a'; 'b'; 'd'}; m.metNames = m.mets;
            m.metComps = [1; 1; 1]; m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([1 -1 0; 0 -0.01 0; 0 1 -1]); m.lb = [0; 0; 0]; m.ub = 1000*[1; 1; 1]; m.rev = [0; 0; 0]; m.c = [0; 0; 0]; m.b = [0; 0; 0];
            m.genes = {}; m.grRules = {''; ''; ''}; m.rxnGeneMat = sparse(3,0);
            t = m; t.id = 'template'; t.rxns = {'T1'}; t.rxnNames = t.rxns; t.mets = {'b'}; t.metNames = t.mets; t.metComps = 1;
            t.S = sparse(1); t.lb = 0; t.ub = 1000; t.rev = 0; t.c = 0; t.b = 0; t.grRules = {''}; t.rxnGeneMat = sparse(1,0);
            evalc('[~, ~, added] = fillGaps(m, {t}, ''algorithm'', ''fastLP'');');
            testCase.verifyEqual(added, {'T1'});
        end

        function canExchangeInvalidDirectionErrors(testCase)
            testCase.verifyError( ...
                @() canExchange(testCase.model, 'neither'), ...
                'RAVEN:badInput');
        end

        function checkProductionReturnsIndices(testCase)
            evalc('notProduced = checkProduction(testCase.model);');
            testCase.verifyClass(notProduced, 'double');
        end

        function checkProductionReturnsExcretionReactionsOnly(testCase)
            % Neither a nor c has a source, so b and d, and a and c, cannot be
            % produced. The returned model holds an excretion reaction for
            % each metabolite, with or without checkNeededForProduction.
            m = struct();
            m.id = 'toy'; m.name = 'toy';
            m.rxns = {'R1'; 'R2'}; m.rxnNames = m.rxns;
            m.mets = {'a'; 'b'; 'c'; 'd'}; m.metNames = m.mets; m.metComps = ones(4,1);
            m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([-1 0; 1 0; 0 -1; 0 1]);
            m.lb = [0; 0]; m.ub = [1000; 1000]; m.rev = [0; 0]; m.c = [0; 0];
            m.b = zeros(4,1);
            m.genes = {}; m.grRules = {''; ''}; m.rxnGeneMat = sparse(2,0);

            [~, ~, ~, ~, plain] = checkProduction(m, 'printDetails', false);
            [notProduced, ~, ~, ~, checked] = checkProduction(m, ...
                'checkNeededForProduction', true, 'printDetails', false);
            testCase.verifyEqual(notProduced, (1:4)');
            testCase.verifyEqual(full(checked.S), full(plain.S));
            testCase.verifyTrue(all(full(sum(checked.S(:, 3:end), 1)) < 0));
        end

        function findLeakMetaboliteProduceReturnsSolution(testCase)
            evalc('[sol, metabolite] = findLeakMetabolite(testCase.model, ''produce'');');
            testCase.verifyNotEmpty(sol);
        end

        function findLeakMetaboliteConsumeReturnsSolution(testCase)
            evalc('[sol, metabolite] = findLeakMetabolite(testCase.model, ''consume'');');
            testCase.verifyNotEmpty(sol);
        end

        function findLeakMetaboliteInvalidDirectionErrors(testCase)
            testCase.verifyError( ...
                @() findLeakMetabolite(testCase.model, 'neither'), ...
                'RAVEN:badInput');
        end

        function deprecatedMakeSomethingStillWorks(testCase)
            % The deprecated/ wrapper must keep returning what it always did.
            % Its warning is once-per-session, so it is not asserted here
            % (ordering across tests would decide whether it fires); the
            % warning itself is covered by tUtils/deprecationWarning*.
            evalc('[sol, metabolite] = makeSomething(testCase.model);');
            testCase.verifyNotEmpty(sol);
        end

        function deprecatedConsumeSomethingStillWorks(testCase)
            evalc('[sol, metabolite] = consumeSomething(testCase.model);');
            testCase.verifyNotEmpty(sol);
        end

        function deprecatedConsumeSomethingKeepsItsOwnArgumentOrder(testCase)
            % consumeSomething's positional order has no allowExcretion,
            % unlike findLeakMetabolite's. Passing its 5th argument
            % (ignoreIntBounds) must reach ignoreIntBounds, not params --
            % forwarding varargin verbatim used to shift it silently.
            evalc(['[sol, metabolite] = consumeSomething(testCase.model, ' ...
                '[], false, false, [], true);']);
            testCase.verifyNotEmpty(sol);
        end

        function fillGapsProducesModel(testCase)
            testCase.assumeMILPSolver();
            modelDB = testCase.model; modelDB.id = 'DB';   % template
            gapModel = removeReactions(modelDB, (1:10));
            gapModel.id = 'gapModel';                      % must differ from template
            evalc('[~,~,~,newModel] = fillGaps(gapModel, modelDB);');
            testCase.verifyClass(newModel, 'struct');
        end

        function gapReportRuns(testCase)
            m = testCase.model;
            m.lb(m.lb > 0) = 0;   % ATP maintenance, which closing the boundary makes infeasible
            evalc('noFluxRxns = gapReport(m);');
            testCase.verifyClass(noFluxRxns, 'cell');
        end

        function gapReportInfeasibleModelErrors(testCase)
            % Maint needs 20 units of a but uptake allows 10.
            m = testCase.tinyModel({'ExA';'Maint'}, sparse([1 -1]), [0;20], [10;1000]);
            err = testCase.gapReportError(m);
            testCase.verifySubstring(err.message, 'under its own bounds');
            testCase.verifySubstring(err.message, 'Maint');
            testCase.verifySubstring(err.message, 'ATP maintenance');
        end

        function gapReportInfeasibleOnceClosedErrors(testCase)
            % Uptake of a comes from the unconstrained a_b: feasible with
            % the boundary open, but Maint cannot run once it is closed.
            m = testCase.tinyModel({'ExA';'Maint'}, sparse([1 -1; -1 0]), [0;1], [10;1000]);
            m.mets = {'a';'a_b'}; m.metNames = m.mets; m.metComps = [1;1];
            m.b = zeros(2,1); m.unconstrained = [0;1];
            err = testCase.gapReportError(m);
            testCase.verifySubstring(err.message, 'once its boundary reactions are closed');
            testCase.verifySubstring(err.message, 'Maint');
        end

        function gapReportInfeasibleOnceClosedWithoutUnconstrainedErrors(testCase)
            % ExA: =>a  Maint: a=>b (forced)  ExB: b=>. Feasible with the
            % exchanges open; Maint cannot run once they are closed.
            m = testCase.tinyModel({'ExA';'Maint';'ExB'}, sparse([1 -1 0; 0 1 -1]), [0;1;0], [10;1000;1000]);
            m.mets = {'a';'b'}; m.metNames = m.mets; m.metComps = [1;1]; m.b = zeros(2,1);
            err = testCase.gapReportError(m);
            testCase.verifySubstring(err.message, 'once its boundary reactions are closed');
            testCase.verifySubstring(err.message, 'Maint');
        end

        function gapReportListsLeaksWithoutUnconstrained(testCase)
            % R1: a=>b and R2: b=>a+c make c from nothing once ExA is closed.
            m = testCase.tinyModel({'ExA';'R1';'R2'}, sparse([1 -1 1; 0 1 -1; 0 0 1]), [0;0;0], [10;1000;1000]);
            m.mets = {'a';'b';'c'}; m.metNames = m.mets; m.metComps = [1;1;1]; m.b = zeros(3,1);
            evalc('[~,~,~,~,~,~,produced] = gapReport(m);');
            testCase.verifyTrue(ismember('c', produced));
        end

        function gapReportKeepsPercentInModelName(testCase)
            % A model.name containing "%" must survive intact in the
            % report header, not be truncated by fprintf misreading it as
            % a format directive.
            m = testCase.model;
            m.lb(m.lb > 0) = 0;
            m.name = 'ecoli 50% subset';
            out = evalc('gapReport(m);');
            testCase.verifySubstring(out, 'ecoli 50% subset');
        end

        function fitTasksShouldFailWarningHasRealNewlineAndPercent(testCase)
            % The SHOULD FAIL warning embeds the task id/description; a
            % literal "\n" must become a real newline (not print as the
            % two characters backslash-n), and a "%" in the task id must
            % survive intact rather than being read as a format directive.
            refModel = testCase.taskTestModel(); refModel.id = 'DB';
            task = testCase.taskTestStruct();
            task.shouldFail = true;
            task.id = 'Task 50% done'; task.description = task.id;
            lastwarn('');
            evalc('fitTasks(refModel, refModel, [], true, [], task);');
            msg = lastwarn();
            testCase.verifySubstring(msg, 'Task 50% done');
            testCase.verifyFalse(contains(msg, '\n'));
        end

        function fitTasksProducesModel(testCase)
            testCase.assumeMILPSolver();
            refModel = testCase.taskTestModel(); refModel.id = 'DB';
            gapModel = removeReactions(refModel, {'R2'}); gapModel.id = 'testModel';
            task = testCase.taskTestStruct();
            evalc('[outModel, addedRxns] = fitTasks(gapModel, refModel, [], true, [], task);');
            testCase.verifyClass(outModel, 'struct');
            testCase.verifyTrue(ismember('R2', outModel.rxns));
        end

        function fitTasksPrintOutputKeepsPercentInTaskId(testCase)
            % The per-task "Added N reaction(s)" notice embeds the task
            % id/description; a "%" there must survive intact, not be
            % read as an fprintf format directive.
            testCase.assumeMILPSolver();
            refModel = testCase.taskTestModel(); refModel.id = 'DB';
            gapModel = removeReactions(refModel, {'R2'}); gapModel.id = 'testModel';
            task = testCase.taskTestStruct();
            task.id = 'Task 50% done'; task.description = task.id;
            out = evalc('fitTasks(gapModel, refModel, [], true, [], task);');
            testCase.verifySubstring(out, 'Task 50% done');
        end

        function fitTasksAcceptsAllMetsShorthands(testCase)
            % ALLMETS and ALLMETSIN[comp] open uptake for a whole model or a
            % whole compartment rather than for a listed metabolite, and
            % write the input bounds along a different route than a named
            % metabolite does. The task needs e[s] out of a[s], and the model
            % is missing R2, the only route from a[s] into the cell.
            testCase.assumeMILPSolver();
            refModel = testCase.taskTestModel(); refModel.id = 'DB';
            gapModel = removeReactions(refModel, {'R2'}); gapModel.id = 'testModel';

            % Opening the extracellular compartment is the same thing as
            % naming a[s], so R2 is still the reaction that has to be added
            task = testCase.taskTestStruct();
            task.inputs = {'ALLMETSIN[s]'};
            evalc('outModel = fitTasks(gapModel, refModel, [], false, [], task);');
            testCase.verifyTrue(ismember('R2', outModel.rxns));

            % ALLMETS also opens uptake of the cytosolic metabolites, e[c]
            % among them, so the task is satisfiable without crossing the
            % membrane at all and nothing needs to be added
            task.inputs = {'ALLMETS'};
            evalc('outModel = fitTasks(gapModel, refModel, [], false, [], task);');
            testCase.verifyFalse(ismember('R2', outModel.rxns));
        end

        function fitTasksRejectsUnknownAllMetsInCompartment(testCase)
            % The compartment named in ALLMETSIN has to exist, otherwise the
            % task silently constrains nothing.
            refModel = testCase.taskTestModel(); refModel.id = 'DB';
            gapModel = removeReactions(refModel, {'R2'}); gapModel.id = 'testModel';
            task = testCase.taskTestStruct();
            task.inputs = {'ALLMETSIN[z]'};
            testCase.verifyError( ...
                @() fitTasks(gapModel, refModel, [], false, [], task), ...
                'RAVEN:badInput');
        end

        function gapFillFastCoreReturnsLogical(testCase)
            % gapFillFastCore should return a logical vector the same length as model.rxns.
            model = testCase.model;
            coreIdx = 1;   % any single reaction as the core
            active = gapFillFastCore(model, coreIdx, 1e-4);
            testCase.verifyClass(active, 'logical');
            testCase.verifyNumElements(active, numel(model.rxns));
            testCase.verifyTrue(active(coreIdx));  % core reaction must be active
        end

        function gapFillFastCoreRejectsTriviallySelfCancelingReversibleCore(testCase)
            % A reversible core reaction touching only its own,
            % otherwise-unused metabolites cannot carry any real
            % steady-state flux (mass balance on those metabolites forces
            % v=0). Forcing both its forward and reverse irreversible
            % copies to >= epsilon must not let them satisfy the core
            % requirement by canceling each other out.
            model = testCase.model;
            r.rxns = {'isolatedRev'};
            r.equations = {'newA[c] <=> newB[c]'};
            evalc('model = addRxns(model, r, 3, ''c'', true);');
            coreIdx = getIndexes(model,'isolatedRev','rxns');
            active = gapFillFastCore(model, coreIdx, 1e-4);
            testCase.verifyFalse(active(coreIdx));
        end

        function fillGapsIdentifiesOwnRxnsWhenRxnFromPreset(testCase)
            % model.rxnFrom, as e.g. getModelFromHomology output already
            % carries it, must not stop fillGaps from recognising the
            % model's own reactions when checking which of them regain
            % flux via the template.
            testCase.assumeMILPSolver();
            modelDB = testCase.model; modelDB.id = 'DB';
            gapModel = removeReactions(modelDB, (1:10));
            gapModel.id = 'gapModel';
            gapModel.rxnFrom = repmat({'someTemplate'}, numel(gapModel.rxns), 1);
            evalc('[newConnected,~,~,newModel] = fillGaps(gapModel, modelDB);');
            testCase.verifyNotEmpty(newConnected);
            testCase.verifyTrue(all(ismember(gapModel.rxns, newModel.rxns)));
        end

        function gapFillFastLPReturnsAddedRxns(testCase)
            % gapFillFastLP should identify database reactions that rescue blocked draft reactions.
            modelDB = testCase.model; modelDB.id = 'DB';
            gapModel = removeReactions(modelDB, modelDB.rxns(1:5));
            gapModel.id = 'gapModel';
            evalc('[addedRxns, newModel, cannotConnect] = gapFillFastLP(gapModel, modelDB, ''verbose'', false);');
            testCase.verifyClass(addedRxns, 'cell');
            testCase.verifyClass(newModel, 'struct');
            testCase.verifyClass(cannotConnect, 'cell');
            % Added reactions must all be present in the returned model and be
            % universal-derived (not original draft reactions). mergeModels
            % appends the template model id to deduplicate reaction IDs shared by
            % draft and DB, so added IDs may carry a '_DB' suffix rather than
            % matching modelDB.rxns verbatim.
            if ~isempty(addedRxns)
                testCase.verifyTrue(all(ismember(addedRxns, newModel.rxns)));
                testCase.verifyFalse(any(ismember(addedRxns, gapModel.rxns)));
            end
        end

        function gapFillTopologicalIdentifiesGaps(testCase)
            % gapFillTopological should return a struct with the expected fields.
            modelDB = testCase.model; modelDB.id = 'DB';
            gapModel = removeReactions(modelDB, modelDB.rxns(1:5));
            gapModel.id = 'gapModel';
            evalc('result = gapFillTopological(gapModel, modelDB, ''verbose'', false);');
            testCase.verifyClass(result, 'struct');
            testCase.verifyTrue(isfield(result, 'reachableMets'));
            testCase.verifyTrue(isfield(result, 'blockedMets'));
            testCase.verifyTrue(isfield(result, 'candidateRxns'));
            testCase.verifyTrue(isfield(result, 'pruningFraction'));
            testCase.verifyClass(result.reachableMets, 'logical');
            testCase.verifyNumElements(result.reachableMets, numel(gapModel.mets));
        end

        function gapFillTopologicalReachesThroughInExchange(testCase)
            % A -> B -> C fed by an 'in' exchange on A. addExchangeRxns writes
            % 'in' as "=> A", which has lb = 0, so a seed test of lb < 0 finds
            % no uptake at all and every metabolite comes back blocked.
            m = testCase.chainModel();
            m = addExchangeRxns(m, 'in', {'A'});
            evalc(['result = gapFillTopological(m, m, ''targets'', ' ...
                '{''A'',''B'',''C''}, ''verbose'', false);']);
            testCase.verifyTrue(all(result.reachableMets));
            testCase.verifyEmpty(result.blockedMets);
        end

        function gapFillTopologicalReachesThroughReversibleExchange(testCase)
            % "A <=>" supplies A too, but is 'reverse' rather than 'uptake'.
            m = testCase.chainModel();
            m = addExchangeRxns(m, 'both', {'A'});
            evalc(['result = gapFillTopological(m, m, ''targets'', ' ...
                '{''A'',''B'',''C''}, ''verbose'', false);']);
            testCase.verifyTrue(all(result.reachableMets));
        end

        function gapFillTopologicalBlocksWithoutExchange(testCase)
            % Without any exchange nothing is producible: the positive control
            % for the two tests above.
            m = testCase.chainModel();
            evalc(['result = gapFillTopological(m, m, ''seeds'', {}, ''targets'', ' ...
                '{''A'',''B'',''C''}, ''verbose'', false);']);
            testCase.verifyFalse(any(result.reachableMets));
            testCase.verifyNumElements(result.blockedMets, 3);
        end

        function gapFillTopologicalDefaultTargetsAreObjectiveMets(testCase)
            % Objective R2 (B -> C): the default targets are its substrate B
            % and its product C. Without an exchange both are blocked.
            m = testCase.chainModel();
            evalc('result = gapFillTopological(m, m, ''verbose'', false);');
            testCase.verifyEqual(sort(result.blockedMets(:)), {'B';'C'});
        end

        function gapFillTopologicalDefaultTargetsNeedObjective(testCase)
            m = testCase.chainModel();
            m.c = [0;0];
            testCase.verifyError(@() gapFillTopological(m, m, 'seeds', {'A'}, ...
                'verbose', false), 'RAVEN:badInput');
        end

        function gapFillMILPRepairsGrowth(testCase)
            testCase.assumeMILPSolver();
            modelDB = testCase.model; modelDB.id = 'DB';
            gapModel = removeReactions(modelDB, modelDB.rxns(1:5));
            gapModel.id = 'gapModel';
            evalc('[addedRxns, newModel, exitFlag] = gapFillMILP(gapModel, modelDB, ''verbose'', false);');
            testCase.verifyClass(addedRxns, 'cell');
            testCase.verifyClass(newModel, 'struct');
            testCase.verifyEqual(exitFlag, 1);
            % The repaired model should be able to produce objective flux.
            sol = solveLP(newModel);
            testCase.verifyNotEmpty(sol.f);
            testCase.verifyGreaterThan(sol.f, 0);
        end

        function gapFillMILPHandlesUnboundedUniversalReaction(testCase)
            % A universal reaction with ub=Inf (RAVEN's own default when no
            % upper-bound annotation is set) must not put an Inf
            % coefficient into the coupling constraint matrix -- SCIP
            % rejects that outright, and Inf*0 is NaN even where it
            % wouldn't be rejected.
            testCase.assumeMILPSolver();
            gapModel = struct();
            gapModel.id='gapModel'; gapModel.rxns={'R1';'ExB'}; gapModel.rxnNames=gapModel.rxns;
            gapModel.mets={'a';'b'}; gapModel.metNames=gapModel.mets; gapModel.metComps=[1;1];
            gapModel.comps={'c'}; gapModel.compNames={'c'};
            gapModel.S=sparse([-1 0; 1 -1]); % R1: a=>b   ExB: b=>
            gapModel.lb=[0;0]; gapModel.ub=[1000;1000]; gapModel.rev=[0;0];
            gapModel.c=[1;0]; gapModel.b=zeros(2,1);
            gapModel.genes={}; gapModel.grRules={'';''}; gapModel.rxnGeneMat=sparse(2,0);

            modelDB = struct();
            modelDB.id='DB'; modelDB.rxns={'ExA'}; modelDB.rxnNames=modelDB.rxns;
            modelDB.mets={'a'}; modelDB.metNames=modelDB.mets; modelDB.metComps=1;
            modelDB.comps={'c'}; modelDB.compNames={'c'};
            modelDB.S=sparse(1,1); modelDB.S(1,1)=1;
            modelDB.lb=0; modelDB.ub=Inf; modelDB.rev=0; modelDB.c=0; modelDB.b=0;
            modelDB.genes={}; modelDB.grRules={''}; modelDB.rxnGeneMat=sparse(1,0);

            evalc(['[addedRxns,newModel,exitFlag] = gapFillMILP(gapModel, modelDB, ' ...
                '''verbose'', false);']);
            testCase.verifyEqual(exitFlag, 1);
            testCase.verifyEqual(addedRxns, {'ExA'});
            sol = solveLP(newModel);
            testCase.verifyGreaterThan(sol.f, 0);
        end

        function gapFillMILPKeepsRenamedUniversalReaction(testCase)
            % A universal reaction whose id collides with an unrelated
            % draft reaction gets renamed by mergeModels; that renamed
            % reaction must still end up in addedRxns and in newModel, not
            % be silently dropped by a lookup keyed on its original name.
            testCase.assumeMILPSolver();
            gapModel = struct();
            gapModel.id='gapModel'; gapModel.rxns={'R1';'Rname'}; gapModel.rxnNames=gapModel.rxns;
            gapModel.mets={'a';'b'}; gapModel.metNames=gapModel.mets; gapModel.metComps=[1;1];
            gapModel.comps={'c'}; gapModel.compNames={'c'};
            gapModel.S=sparse([-1 0; 1 -1]); % R1: a=>b   Rname (draft): b=>, irrelevant to growth
            gapModel.lb=[0;0]; gapModel.ub=[1000;1000]; gapModel.rev=[0;0];
            gapModel.c=[1;0]; gapModel.b=zeros(2,1);
            gapModel.genes={}; gapModel.grRules={'';''}; gapModel.rxnGeneMat=sparse(2,0);

            modelDB = struct();
            % Same id "Rname" as the draft's, but a completely different
            % reaction: this is the one actually needed to enable growth.
            modelDB.id='DB'; modelDB.rxns={'Rname'}; modelDB.rxnNames=modelDB.rxns;
            modelDB.mets={'a'}; modelDB.metNames=modelDB.mets; modelDB.metComps=1;
            modelDB.comps={'c'}; modelDB.compNames={'c'};
            modelDB.S=sparse(1,1); modelDB.S(1,1)=1; % =>a
            modelDB.lb=0; modelDB.ub=1000; modelDB.rev=0; modelDB.c=0; modelDB.b=0;
            modelDB.genes={}; modelDB.grRules={''}; modelDB.rxnGeneMat=sparse(1,0);

            evalc(['[addedRxns,newModel,exitFlag] = gapFillMILP(gapModel, modelDB, ' ...
                '''verbose'', false);']);
            testCase.verifyEqual(exitFlag, 1);
            testCase.verifyNotEmpty(addedRxns);
            sol = solveLP(newModel);
            testCase.verifyGreaterThan(sol.f, 0);
        end

        function gapFillMILPKeepsForcedFlux(testCase)
            % A draft reaction with a forced flux (lb > 0, like a
            % maintenance drain) keeps its lower bound. Maint takes 5 of
            % the 10 units of a, so growth 8 needs the extra uptake U1;
            % dropping the forced flux would reach 8 with no repair at all.
            evalc('setRavenSolver(''glpk'')');
            warnState = warning('off','RAVEN:glpkMILP');
            testCase.addTeardown(@() warning(warnState));
            gapModel = struct();
            gapModel.id='gapModel'; gapModel.rxns={'ExA';'R1';'Grow';'Maint'}; gapModel.rxnNames=gapModel.rxns;
            gapModel.mets={'a';'b'}; gapModel.metNames=gapModel.mets; gapModel.metComps=[1;1];
            gapModel.comps={'c'}; gapModel.compNames={'c'};
            gapModel.S=sparse([1 -1 0 -1; 0 1 -1 0]); % ExA: =>a  R1: a=>b  Grow: b=>  Maint: a=>
            gapModel.lb=[0;0;0;5]; gapModel.ub=[10;1000;1000;1000]; gapModel.rev=[0;0;0;0];
            gapModel.c=[0;0;1;0]; gapModel.b=zeros(2,1);
            gapModel.genes={}; gapModel.grRules={'';'';'';''}; gapModel.rxnGeneMat=sparse(4,0);

            modelDB = struct();
            modelDB.id='DB'; modelDB.rxns={'U1'}; modelDB.rxnNames=modelDB.rxns;
            modelDB.mets={'a'}; modelDB.metNames=modelDB.mets; modelDB.metComps=1;
            modelDB.comps={'c'}; modelDB.compNames={'c'};
            modelDB.S=sparse(1,1); modelDB.S(1,1)=1; % =>a
            modelDB.lb=0; modelDB.ub=10; modelDB.rev=0; modelDB.c=0; modelDB.b=0;
            modelDB.genes={}; modelDB.grRules={''}; modelDB.rxnGeneMat=sparse(1,0);

            evalc(['[addedRxns,newModel,exitFlag] = gapFillMILP(gapModel, modelDB, ' ...
                '''minGrowth'', 8, ''verbose'', false);']);
            testCase.verifyEqual(exitFlag, 1);
            testCase.verifyEqual(addedRxns, {'U1'});
            testCase.verifyEqual(newModel.lb(ismember(newModel.rxns, 'Maint')), 5);
            sol = solveLP(newModel);
            testCase.verifyGreaterThanOrEqual(sol.f, 8 - 1e-6);
        end

        function gapFillMILPUsesFiniteBoundsAsBigM(testCase)
            % A universal reaction with ub 5000 can carry a growth floor of
            % 1500 although bigM is 1000: only infinite bounds use bigM.
            evalc('setRavenSolver(''glpk'')');
            warnState = warning('off','RAVEN:glpkMILP');
            testCase.addTeardown(@() warning(warnState));
            gapModel = struct();
            gapModel.id='gapModel'; gapModel.rxns={'ExA';'Bio'}; gapModel.rxnNames=gapModel.rxns;
            gapModel.mets={'a';'b'}; gapModel.metNames=gapModel.mets; gapModel.metComps=[1;1];
            gapModel.comps={'c'}; gapModel.compNames={'c'};
            gapModel.S=sparse([1 0; 0 -1]); % ExA: =>a  Bio: b=>
            gapModel.lb=[0;0]; gapModel.ub=[5000;5000]; gapModel.rev=[0;0];
            gapModel.c=[0;1]; gapModel.b=zeros(2,1);
            gapModel.genes={}; gapModel.grRules={'';''}; gapModel.rxnGeneMat=sparse(2,0);

            modelDB = struct();
            modelDB.id='DB'; modelDB.rxns={'T1'}; modelDB.rxnNames=modelDB.rxns;
            modelDB.mets={'a';'b'}; modelDB.metNames=modelDB.mets; modelDB.metComps=[1;1];
            modelDB.comps={'c'}; modelDB.compNames={'c'};
            modelDB.S=sparse([-1;1]); % T1: a=>b
            modelDB.lb=0; modelDB.ub=5000; modelDB.rev=0; modelDB.c=0; modelDB.b=zeros(2,1);
            modelDB.genes={}; modelDB.grRules={''}; modelDB.rxnGeneMat=sparse(1,0);

            evalc(['[addedRxns,newModel,exitFlag] = gapFillMILP(gapModel, modelDB, ' ...
                '''minGrowth'', 1500, ''bigM'', 1000, ''verbose'', false);']);
            testCase.verifyEqual(exitFlag, 1);
            testCase.verifyEqual(addedRxns, {'T1'});
        end

        function gapFillMILPKeepsDraftDirections(testCase)
            % A draft reaction running in the wrong direction is not
            % reversed: with only that repair available the MILP has no
            % solution, and the draft bounds are returned unchanged.
            evalc('setRavenSolver(''glpk'')');
            warnState = warning('off','RAVEN:glpkMILP');
            testCase.addTeardown(@() warning(warnState));
            gapModel = struct();
            gapModel.id='gapModel'; gapModel.rxns={'ExB';'R1';'Grow'}; gapModel.rxnNames=gapModel.rxns;
            gapModel.mets={'a';'b'}; gapModel.metNames=gapModel.mets; gapModel.metComps=[1;1];
            gapModel.comps={'c'}; gapModel.compNames={'c'};
            gapModel.S=sparse([0 -1 -1; 1 1 0]); % ExB: =>b  R1: a=>b  Grow: a=>
            gapModel.lb=[0;0;0]; gapModel.ub=[10;1000;1000]; gapModel.rev=[0;0;0];
            gapModel.c=[0;0;1]; gapModel.b=zeros(2,1);
            gapModel.genes={}; gapModel.grRules={'';'';''}; gapModel.rxnGeneMat=sparse(3,0);

            modelDB = struct();
            modelDB.id='DB'; modelDB.rxns={'Other'}; modelDB.rxnNames=modelDB.rxns;
            modelDB.mets={'b'}; modelDB.metNames=modelDB.mets; modelDB.metComps=1;
            modelDB.comps={'c'}; modelDB.compNames={'c'};
            modelDB.S=sparse(1,1); modelDB.S(1,1)=-1; % b=>
            modelDB.lb=0; modelDB.ub=1000; modelDB.rev=0; modelDB.c=0; modelDB.b=0;
            modelDB.genes={}; modelDB.grRules={''}; modelDB.rxnGeneMat=sparse(1,0);

            evalc(['[addedRxns,newModel,exitFlag] = gapFillMILP(gapModel, modelDB, ' ...
                '''minGrowth'', 1, ''verbose'', false);']);
            testCase.verifyEqual(exitFlag, -1);
            testCase.verifyEmpty(addedRxns);
            testCase.verifyEqual(newModel.lb, gapModel.lb);
        end

        function fillGapsDispatchesFastLP(testCase)
            % fillGaps with 'algorithm','fastLP' should reach gapFillFastLP.
            modelDB = testCase.model; modelDB.id = 'DB';
            gapModel = removeReactions(modelDB, modelDB.rxns(1:5));
            gapModel.id = 'gapModel';
            evalc('[~,cannotConnect,addedRxns,newModel,exitFlag] = fillGaps(gapModel, modelDB, ''algorithm'', ''fastLP'', ''verbose'', false);');
            testCase.verifyClass(newModel, 'struct');
            testCase.verifyEqual(exitFlag, 1);
        end

        function fillGapsDispatchesGapfillMILP(testCase)
            testCase.assumeMILPSolver();
            modelDB = testCase.model; modelDB.id = 'DB';
            gapModel = removeReactions(modelDB, modelDB.rxns(1:5));
            gapModel.id = 'gapModel';
            evalc('[~,~,addedRxns,newModel,exitFlag] = fillGaps(gapModel, modelDB, ''algorithm'', ''gapfillMILP'', ''verbose'', false);');
            testCase.verifyClass(newModel, 'struct');
            testCase.verifyEqual(exitFlag, 1);
        end


        function fillGapsAddsReactionThatRunsBackwards(testCase)
            % The only repair is an irreversible reaction written backwards.
            testCase.assumeMILPSolver();
            model = growthGapModel();
            model.lb(2) = 1;
            db = buildToyModel('DB', {'T1'}, {'a';'b'}, [1;-1], -1000, 0);
            evalc(['[~,~,added,newModel,exitFlag] = fillGaps(model, db, ' ...
                '''useModelConstraints'', true, ''supressWarnings'', true);']);
            testCase.verifyEqual(added, {'T1'});
            testCase.verifyEqual(exitFlag, 1);
            sol = solveLP(newModel);
            testCase.verifyNotEmpty(sol.x);
        end

        function fillGapsConnectsDraftReactionThatRunsBackwards(testCase)
            % The blocked draft reaction R1 (d => m, lb<0, ub=0) needs m.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'ExA';'R1';'ExD'}, {'a';'m';'d'}, ...
                [1 0 0;0 1 0;0 -1 -1], [0;-1000;0], [10;0;1000]);
            db = buildToyModel('DB', {'T1'}, {'a';'m'}, [-1;1], 0, 1000);
            evalc('[connected,~,added] = fillGaps(model, db, ''supressWarnings'', true);');
            testCase.verifyTrue(ismember('R1', connected));
            testCase.verifyEqual(added, {'T1'});
        end

        function fillGapsWithoutUsableTemplateReactionAddsNothing(testCase)
            % The template holds a dead end only, and the model has a forced flux.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'ExA';'Maint'}, {'a'}, [1 -1], [0;1], [10;1000]);
            db = buildToyModel('DB', {'U1'}, {'x';'y'}, [-1;1], 0, 1000);
            evalc('[~,~,added,newModel,exitFlag] = fillGaps(model, db, ''supressWarnings'', true);');
            testCase.verifyEmpty(added);
            testCase.verifyEqual(exitFlag, 1);
            testCase.verifyEqual(newModel, model);
        end

        function fillGapsWithNetProductionKeepsTheBField(testCase)
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'ExA';'R2'}, {'a';'m';'d'}, ...
                [1 0;0 -1;0 1], [0;0], [10;1000]);
            db = buildToyModel('DB', {'T1'}, {'a';'m'}, [-1;1], 0, 1000);
            evalc(['[~,~,added,newModel] = fillGaps(model, db, ' ...
                '''allowNetProduction'', true, ''supressWarnings'', true);']);
            testCase.verifyEqual(added, {'T1'});
            testCase.verifyEqual(newModel.b, zeros(numel(newModel.mets),1));
            testCase.verifyEqual(newModel.id, 'draft');
            testCase.verifyEqual(newModel.name, 'draft');
        end

        function fillGapsFastLPUsesAllTemplates(testCase)
            model = growthGapModel();
            db1 = buildToyModel('DB1', {'U1'}, {'x';'y'}, [-1;1], 0, 1000);
            db2 = buildToyModel('DB2', {'T1'}, {'a';'b'}, [-1;1], 0, 1000);
            evalc(['[~,cannotConnect,added] = fillGaps(model, {db1,db2}, ' ...
                '''algorithm'', ''fastLP'', ''verbose'', false);']);
            testCase.verifyEqual(added, {'T1'});
            testCase.verifyEmpty(cannotConnect);
        end

        function fillGapsRefusesUnknownAlgorithm(testCase)
            model = growthGapModel();
            db = buildToyModel('DB', {'T1'}, {'a';'b'}, [-1;1], 0, 1000);
            testCase.verifyError(@() fillGaps(model, db, 'algorithm', 'swiftLP'), ...
                'RAVEN:badInput');
        end

        function gapFillingReturnsNoUnusedMetabolitesAndGenes(testCase)
            % U1 of the database is not needed; x, y and GX belong to it only.
            testCase.assumeMILPSolver();
            model = growthGapModel();
            db = buildToyModel('DB', {'T1';'U1'}, {'a';'b';'x';'y'}, ...
                [-1 0;1 0;0 -1;0 1], [0;0], [1000;1000]);
            db.genes = {'GX'}; db.grRules = {'';'GX'}; db.rxnGeneMat = sparse([0;1]);
            evalc('[~, fast] = gapFillFastLP(model, db, ''verbose'', false);');
            evalc('[~, milp] = gapFillMILP(model, db, ''minGrowth'', 1, ''verbose'', false);');
            for m = [{fast} {milp}]
                testCase.verifyEqual(sort(m{1}.rxns), {'Bio';'ExA';'T1'});
                testCase.verifyEqual(sort(m{1}.mets), {'a';'b'});
                testCase.verifyEmpty(m{1}.genes);
                testCase.verifyEqual(m{1}.id, 'draft');
            end
        end

        function gapFillMILPIgnoresObjectiveOfTheDatabase(testCase)
            % The database has a biomass reaction that needs a only. The draft
            % biomass needs e, which takes two reactions.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'ExA';'Bio'}, {'a';'e'}, [1 0;0 -1], [0;0], [10;1000]);
            model.c = [0;1];
            db = buildToyModel('DB', {'T1';'T2';'BioDB'}, {'a';'m';'e'}, ...
                [-1 0 -1;1 -1 0;0 1 0], zeros(3,1), 1000*ones(3,1));
            db.c = [0;0;1];
            evalc(['[added,newModel,exitFlag] = gapFillMILP(model, db, ''minGrowth'', 1, ' ...
                '''verbose'', false);']);
            testCase.verifyEqual(exitFlag, 1);
            testCase.verifyEqual(sort(added), {'T1';'T2'});
            sol = solveLP(newModel);
            testCase.verifyEqual(sol.x(strcmp(newModel.rxns,'Bio')), 10, 'AbsTol', 1e-6);
        end

        function gapFillFastLPAddsReactionThatRunsBackwards(testCase)
            model = growthGapModel();
            db = buildToyModel('DB', {'T1'}, {'a';'b'}, [1;-1], -1000, 0);
            evalc('[added,newModel,cannotConnect] = gapFillFastLP(model, db, ''verbose'', false);');
            testCase.verifyEqual(added, {'T1'});
            testCase.verifyEmpty(cannotConnect);
            sol = solveLP(newModel);
            testCase.verifyEqual(sol.f, 10, 'AbsTol', 1e-6);
        end

        function gapFillFastCoreActivatesBackwardCoreReaction(testCase)
            % T1 only allows a negative flux: a => b.
            m = buildToyModel('m', {'ExA';'T1';'ExB'}, {'a';'b'}, ...
                [1 1 0;0 -1 -1], [0;-1000;0], [10;0;1000]);
            testCase.verifyEqual(gapFillFastCore(m, {'T1'}, 1e-4), true(3,1));
        end

        function gapFillTopologicalSkipsClosedUptake(testCase)
            % => a is closed, so neither a nor b can be produced. T1 of the
            % database is closed too, and is no candidate.
            m = buildToyModel('draft', {'UpA';'R1';'Bio'}, {'a';'b'}, ...
                [1 -1 0;0 1 -1], zeros(3,1), [0;1000;1000]);
            m.c = [0;0;1];
            db = buildToyModel('DB', {'T1';'T2'}, {'b'}, [1 1], [0;0], [0;1000]);
            lastwarn('');
            evalc('r = gapFillTopological(m, db, ''verbose'', false);');
            testCase.verifyFalse(any(r.reachableMets));
            testCase.verifyEqual(r.blockedMets, {'b'});
            testCase.verifyEqual(r.candidateRxns, {{'T2'}});
        end

        function checkProductionConnectsCoSubstrates(testCase)
            % a => b, and p + q => r where nothing supplies p or q. An uptake
            % of p alone produces p, but not r.
            m = buildToyModel('m', {'R1';'R2'}, {'a';'b';'p';'q';'r'}, ...
                [-1 0;1 0;0 -1;0 -1;0 1], [0;0], [1000;1000]);
            evalc('[notProduced,~,needed,minToConnect] = checkProduction(m, true, [], false);');
            testCase.verifyEqual(notProduced, (1:5)');
            expected = logical(eye(5));
            expected(1,2) = true;
            testCase.verifyEqual(needed, expected);
            testCase.verifyEqual(minToConnect{1}, 'a[c] (connects 2 metabolites)');
            testCase.verifyEqual(numel(minToConnect), 4);
        end

        function checkProductionMatchesHaveFluxOnTextbookModel(testCase)
            % The matrix is the one that haveFlux gives when the uptake of one
            % metabolite is opened at a time.
            m = removeReactions(testCase.model, (1:5));
            m.lb(m.lb>0) = 0;
            [~,ex] = getExchangeRxns(m);
            m.lb(ex) = 0; m.ub(ex) = 0;
            evalc('[notProduced,~,needed,~,exModel] = checkProduction(m, true, [], false);');
            testCase.assertGreaterThan(numel(notProduced), 3);
            cols = numel(m.rxns) + notProduced;
            for i = [1 numel(notProduced)]
                t = exModel;
                t.lb(cols(i)) = -1000; t.ub(cols(i)) = 0;
                expected = haveFlux(t, 1e-5, t.rxns(cols));
                expected(i) = true;
                testCase.verifyEqual(needed(i,:)', expected);
            end
        end

        function gapReportReturnsIdsOfMetabolitesThatAreNotProduced(testCase)
            m = buildToyModel('m', {'ExA';'R1';'Out';'R2'}, {'a';'b';'x';'y'}, ...
                [1 -1 0 0;0 1 -1 0;0 0 0 -1;0 0 0 1], zeros(4,1), [10;1000;1000;1000]);
            evalc('[~,~,~,notProduced] = gapReport(m);');
            testCase.verifyEqual(notProduced, {'x';'y'});
        end

        function fitTasksFailsTaskWithUnknownMetabolite(testCase)
            % The input is in neither model. The last metabolite p of the
            % model must not be opened instead.
            model = buildToyModel('draft', {'R1'}, {'e';'p'}, [1;-1], 0, 1000);
            ref = buildToyModel('DB', {'R9'}, {'e';'p'}, [-1;1], 0, 1000);
            tasks = [buildToyTask('glukose[c]','e[c]'), buildToyTask('p[c]','nothing[c]'), ...
                buildToyTask('p[c]','e[c]')];
            lastwarn('');
            evalc(['[outModel,added,failed] = fitTasks(model, ref, [], ' ...
                '''printOutput'', false, ''taskStructure'', tasks);']);
            testCase.verifyEqual(failed, [true;true;false]);
            testCase.verifyFalse(any(added(:)));
            testCase.verifyEqual(outModel.mets, model.mets);
            testCase.verifySubstring(lastwarn, 'in neither model');
        end

        function fitTasksAppliesChangedBoundsToTheReference(testCase)
            % The task blocks R2, which only the reference has.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'Dummy'}, {'a';'b';'z'}, [-1;0;1], 0, 1000);
            ref = buildToyModel('DB', {'R2';'R3a';'R3b'}, {'a';'b';'m'}, ...
                [-1 -1 0;1 0 1;0 1 -1], zeros(3,1), 1000*ones(3,1));
            task = buildToyTask('a[c]','b[c]');
            task.changed = {'R2'}; task.LBrxn = 0; task.UBrxn = 0;
            evalc(['[outModel,added] = fitTasks(model, ref, [], ''printOutput'', false, ' ...
                '''taskStructure'', task);']);
            testCase.verifyEqual(added, [false;true;true]);
            testCase.verifyEqual(outModel.id, 'draft');
        end

        function fitTasksForcesFluxOnlyInTheReactionOfTheModel(testCase)
            % The task forces R1, which both models have. Only T1 is missing.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'R1'}, {'a';'m';'b'}, [-1;1;0], 0, 1000);
            ref = buildToyModel('DB', {'R1';'T1'}, {'a';'m';'b'}, ...
                [-1 0;1 -1;0 1], [0;0], [1000;1000]);
            task = buildToyTask('a[c]','b[c]');
            task.changed = {'R1'}; task.LBrxn = 1; task.UBrxn = NaN;
            evalc(['[~,added] = fitTasks(model, ref, [], ''printOutput'', false, ' ...
                '''taskStructure'', task);']);
            testCase.verifyEqual(added, [false;true]);
        end

        function fitTasksAcceptsEquationWithNewMetabolite(testCase)
            % m is in the reference only and is used in an equation of the task.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'R1'}, {'p';'e'}, [-1;1], 0, 1000);
            ref = buildToyModel('DB', {'R5'}, {'a';'m'}, [-1;1], 0, 1000);
            task = buildToyTask('a[c]','e[c]');
            task.equations = {'m[c] => p[c]'}; task.LBequ = 0; task.UBequ = 1000;
            evalc(['[outModel,added,failed] = fitTasks(model, ref, [], ''printOutput'', false, ' ...
                '''taskStructure'', task);']);
            testCase.verifyFalse(failed);
            testCase.verifyTrue(added);
            testCase.verifyEqual(sort(outModel.rxns), {'R1';'R5'});
        end

        function fitTasksAddsCompartmentOfTaskMetabolite(testCase)
            % The task produces x in the mitochondrion, which the draft lacks.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'Dummy'}, {'a';'z'}, [-1;1], 0, 1000);
            ref = buildToyModel('DB', {'T1'}, {'a';'x'}, [-1;1], 0, 1000);
            ref.comps = {'c';'m'}; ref.compNames = {'cytosol';'mitochondrion'};
            ref.metComps = [1;2];
            task = buildToyTask('a[c]','x[m]');
            evalc(['[outModel,added] = fitTasks(model, ref, [], ''printOutput'', false, ' ...
                '''taskStructure'', task);']);
            testCase.verifyTrue(added);
            testCase.verifyEqual(outModel.comps, {'c';'m'});
            testCase.verifyEqual(outModel.compNames, {'cytosol';'mitochondrion'});
        end

        function fitTasksReportsAddedReactionThatWasRenamed(testCase)
            % R1 of the draft is closed; the open R1 of the reference is added
            % under another id.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'R1'}, {'a';'b'}, [-1;1], 0, 0);
            ref = buildToyModel('DB', {'R1'}, {'a';'b'}, [-1;1], 0, 1000);
            task = buildToyTask('a[c]','b[c]');
            evalc(['[outModel,added] = fitTasks(model, ref, [], ''printOutput'', false, ' ...
                '''taskStructure'', task);']);
            testCase.verifyEqual(outModel.rxns, {'R1';'R1_DB'});
            testCase.verifyTrue(added);
        end

        function fitTasksPreMergedPrintsFluxesOfTheTask(testCase)
            % The printed fluxes are those of the gap-filled task.
            testCase.assumeMILPSolver();
            model = buildToyModel('draft', {'Dummy'}, {'a';'b';'z'}, [-1;0;1], 0, 1000);
            ref = buildToyModel('DB', {'Dummy';'T1';'T2'}, {'a';'b';'z'}, ...
                [-1 -1 0;0 1 -1;1 0 1], zeros(3,1), 1000*ones(3,1));
            task = buildToyTask('a[c]','b[c]');
            task.printFluxes = true;
            out = evalc(['fitTasks(model, ref, [], ''taskStructure'', task, ' ...
                '''gapFillMode'', ''preMerged'');']);
            testCase.verifySubstring(out, 'T1 (');
            testCase.verifyFalse(contains(out, 'T2 ('));
        end
    end

    methods (Access = private)
        function m = chainModel(~)
            % A -> B -> C, no exchanges; the caller adds the ones it needs.
            m = struct();
            m.rxns = {'R1';'R2'}; m.rxnNames = {'R1';'R2'};
            m.mets = {'A';'B';'C'}; m.metNames = {'A';'B';'C'}; m.metComps = [1;1;1];
            m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([-1 0; 1 -1; 0 1]);
            m.lb = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [0;1];
            m.b = [0;0;0];
            m.genes = {}; m.grRules = {'';''}; m.rxnGeneMat = sparse(2,0);
        end

        function m = tinyModel(~, rxns, S, lb, ub)
            % One-compartment model with metabolite a and no objective.
            n = numel(rxns);
            m = struct();
            m.id = 'tiny'; m.name = 'tiny';
            m.rxns = rxns; m.rxnNames = rxns;
            m.mets = {'a'}; m.metNames = {'a'}; m.metComps = 1;
            m.comps = {'c'}; m.compNames = {'c'};
            m.S = S; m.lb = lb; m.ub = ub; m.rev = zeros(n,1); m.c = zeros(n,1);
            m.b = 0;
            m.genes = {}; m.grRules = repmat({''},n,1); m.rxnGeneMat = sparse(n,0);
        end

        function err = gapReportError(testCase, m)
            % The error gapReport raises on m, checked to be RAVEN:infeasibleModel.
            err = [];
            try
                evalc('gapReport(m);');
            catch err
            end
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'RAVEN:infeasibleModel');
        end
    end
end

function m = buildToyModel(id, rxns, mets, S, lb, ub)
% One-compartment model without genes and objective. The metabolite names are
% the ids.
n = numel(rxns);
m = struct();
m.id = id; m.name = id;
m.rxns = rxns; m.rxnNames = rxns;
m.mets = mets; m.metNames = mets; m.metComps = ones(numel(mets),1);
m.comps = {'c'}; m.compNames = {'cytosol'};
m.S = sparse(S); m.lb = lb; m.ub = ub; m.rev = double(lb<0 & ub>0);
m.c = zeros(n,1); m.b = zeros(numel(mets),1);
m.genes = cell(0,1); m.grRules = repmat({''},n,1); m.rxnGeneMat = sparse(n,0);
end

function m = growthGapModel()
% => a and b => (the objective): a => b is missing.
m = buildToyModel('draft', {'ExA';'Bio'}, {'a';'b'}, [1 0;0 -1], [0;0], [10;1000]);
m.c = [0;1];
end

function t = buildToyTask(in, out)
% Take up at most 10 of the metabolite in and produce 1 of out.
t = struct('id','T1','description','toy task','shouldFail',false, ...
    'printFluxes',false,'comments','','inputs',{{in}},'LBin',0,'UBin',10, ...
    'outputs',{{out}},'LBout',1,'UBout',1,'equations',{{}},'LBequ',[], ...
    'UBequ',[],'changed',{{}},'LBrxn',[],'UBrxn',[]);
end
