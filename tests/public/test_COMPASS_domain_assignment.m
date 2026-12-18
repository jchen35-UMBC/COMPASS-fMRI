function tests = test_COMPASS_domain_assignment
%TEST_COMPASS_DOMAIN_ASSIGNMENT Compact checks of expanded-set policy.
tests = functiontests(localfunctions);
end

function testExpandedSetUsesClassAndSpecialDomainRules(testCase)
R = struct();
R.ComponentPriorityTable = synthetic_component_table();

opts = struct('verbose', false, 'attachToComponentPriorityTable', false);
[~, assignment] = assign_COMPASS_functional_domains(R, opts);

verifyEqual(testCase, assignment.DomainComponentIDs.VI, [1 7]);
verifyEqual(testCase, assignment.DomainComponentIDs.CB, 2);
verifyEqual(testCase, assignment.DomainComponentIDs.SC, 3);
verifyEqual(testCase, assignment.DomainComponentIDs.DM, 7);

subcorticalRows = assignment.LongTable.Domain == "Subcortical";
row4 = subcorticalRows & assignment.LongTable.IC == 4;
verifyTrue(testCase, assignment.LongTable.DomainPass(row4));
verifyFalse(testCase, assignment.LongTable.Included(row4));

visualRows = assignment.LongTable.Domain == "Visual";
verifyFalse(testCase, assignment.LongTable.Included( ...
    visualRows & assignment.LongTable.IC == 5));
verifyFalse(testCase, assignment.LongTable.Included( ...
    visualRows & assignment.LongTable.IC == 6));
end

function testMembershipThresholdIsInclusive(testCase)
T = synthetic_component_table();
T = T(1,:);
T.DominantAllenDomainEnergyFracTotal_EnergyLabel = 0.25;
R = struct('ComponentPriorityTable', T);

opts = struct('verbose', false, 'attachToComponentPriorityTable', false);
[~, assignment] = assign_COMPASS_functional_domains(R, opts);

visualRow = assignment.LongTable.Domain == "Visual";
verifyTrue(testCase, assignment.LongTable.EnergyPass(visualRow));
verifyTrue(testCase, assignment.LongTable.Included(visualRow));
end

function testConcerningTierRequiresBothOverlapsInSameDomain(testCase)
T = synthetic_component_table();
T = T([1 7],:);
T.TemporalTier(:) = 4;
labels = ["Subcortical","Auditory","Sensorimotor","Visual", ...
    "Cognitive Control","Default Mode","Cerebellar"];
energy = zeros(7,numel(labels));
activation = energy;
energy([1 7],4) = [0.25;0.40];
activation([1 7],4) = [0.24;0.25];
activation(7,6) = 0.35;
atlas = struct('Labels',labels,'EnergyFracTotal',energy,'ActivationFracTotal',activation);
R = struct('ComponentPriorityTable',T,'AnatomicalEval',struct('AllenDomains',atlas));
[~,assignment] = assign_COMPASS_functional_domains(R,struct('verbose',false));
verifyEqual(testCase,assignment.DomainComponentIDs.VI,7);
verifyEmpty(testCase,assignment.DomainComponentIDs.DM);
end

function T = synthetic_component_table()
IC = (1:7).';
PriorityClass = [ ...
    "A: primary cortical candidate"; ...
    "C: manual review candidate"; ...
    "D: special-domain candidate"; ...
    "D: special-domain candidate"; ...
    "E: low-priority / artifact-suspect"; ...
    "C: manual review candidate"; ...
    "A: primary cortical candidate"];
CandidateTrack = ["cortical ICN";"mixed/review";"subcortical"; ...
    "brainstem";"artifact/review";"mixed/review";"cortical ICN"];
TissueTier = ones(7,1);
SpatialTier = ones(7,1);
TemporalTier = ones(7,1);
HardAnatomyFlag = false(7,1);
VentricleEnergyFrac = [0;0;0;0;0;0.25;0];
DominantAllenDomain_Energy = ["Visual";"";"Subcortical"; ...
    "Subcortical";"Visual";"Visual";"Visual"];
DominantAllenDomainEnergyFracTotal_EnergyLabel = ...
    [0.25;NaN;0.30;0.30;0.40;0.30;0.40];
DominantAllenDomain_Activation = ["";"Cerebellar";"";"";"";""; ...
    "Default Mode"];
DominantAllenDomainActivationFracTotal_ActivationLabel = ...
    [NaN;0.30;NaN;NaN;NaN;NaN;0.35];

T = table(IC, PriorityClass, CandidateTrack, TissueTier, SpatialTier, ...
    TemporalTier, HardAnatomyFlag, VentricleEnergyFrac, ...
    DominantAllenDomain_Energy, ...
    DominantAllenDomainEnergyFracTotal_EnergyLabel, ...
    DominantAllenDomain_Activation, ...
    DominantAllenDomainActivationFracTotal_ActivationLabel);
end
