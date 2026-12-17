% Simulation implementation of the IM - Simulates several experiments
% This is the master script for selecting models, experiments, and parameter values
% Version using the KO/Manohar mediated-binding mechanism

clear all
close all

global E
global C
global P
%path(strcat(pwd,'\Compiling'),path);

model = 1;  % 1 = IMSim

% Experiments
% 1: Continuous reproduction, sequential presentation in separate locations, cue by location, SPC, n responses (Oberauer & Lin, 2023)
% 2: Continuous reproduction, sequential presentation in one location, cue by feature, SPC, 1 response (Gorgoraptis et al.)
% 3: Continuous reproduction, forward serial recall
% 4: Continuous reproduction, sequential vs. simultaneous presentation, set size (+ CDA and alpha power)
% 5: Continuous reproduction, setsize + RI (Pertzov)
% 6: Continuous reproduction, seq. vs. sim. encoding of bindings between 2 features (Shepherdson et al., 2022)
% 7: Continuous reproduction, sim. vs seq. with varying presentation rates: UZH students (Zepp & Oberauer, in prep)
% 8: Continuous reproduction, sim. vs seq. with varying presentation rates: Prolific (Zepp & Oberauer, in prep)
% 9: Continuous reproduction, 2 arrays with varying set sizes and inter-array time (Zepp & Oberauer, in prep)
% 10: Continuous reproduction, consolidation time and mask SOA (Ricker & Sandry, 2018)
% 11: Continuous reproduction, setsize + mask-SOA (Bays et al., 2011); 
% 12: Continuous reproduction, masking (Agaoglu et al., 2015)
% 13: Continuous reproduction, CDA, individual differences 
% 14: Continuous reproduction, channel tuning functions from IEM
% 15: Continuous reproduction, track CDA, alpha power, and IEM-CTF over time, simultaneous presentation (Fukuda et al., 2015)
% 16: Continuous reproduction, track CDA, alpha power, and IEM-CTF over time, sequential presentation (Wang et al., 2019)
% 17: Continuous reproduction, multi-feature objects and CDA
% 18: Continuous reproduction, simultaneous presentation, set size + pre-cue
% 19: Continuous reproduction, simultaneous presentation, set size + retro-cue
% 20: Continuous reproduction, cue-target interval
% 21: Continuous reproduction, wheel-attraction effect (Souza et al., 2016, JEP:HPP, Exp. 6)
% 22: Continuous reproduction, guided refreshing (Souza et al., 2015, ANYAS)
% 23: Continuous reproduction, removal (Williams & Woodman, 2012)
% 24: Continuous reproduction, removal (Gunseli et al., 2015)
% 25: Continuous reproduction, varying RI and absence of test interference (Hautekiet & Oberauer, 2026)
% 26: Continuous reproduction, double-cue with IEM-CFT of feature content
% 27: Continuous reproduction, interruption with CTF (van Moorselaar et al. 2017)
% 28: CD, setsize, retrocue
% 29: CD, set size and continuous degrees of change
% 30: CD with retro-cueing and re-loading (Souza et al., 2014, JEP:HPP, Exp. 2)
% 31: CD with retro-cue and response selection delay
% 32: CD with 2-cue intrusion (Rerko & Oberauer, 2013, Exp. 2)
% 33: CD with 3-cue ABA vs. CBA (Rerko & Oberauer, 2013, Exp. 3)
% 34: CD with SOA (array, cue) to test sensory memory (Pratte & Greene, 2023, Exp. 1)
% 35: Change localization with variation of response set size (He, Kellen & Singmann, 2026)
% 36: Dual-task consolidation (Nieuwenstein & Wyble, 2015)
% 37: Dual-task consolidation (Stevanovski & Jolicoeur, 2007)
% 38: Discrete whole report, number of correct responses (Adam et al., 2017)
% 39: Continuous reproduction, sensory memory (Tomic & Bays, 2024)

% 40 = Test retro-cue mechanisms individually
% 41 = Test retro-cue mechanisms fully crossed, for single and dual retro-cue
% 42 = Retro-cue & strengthening
% 43 = Setsize and Alpha oscillations of spatial attention
% 44 = Effect of Nb on accuracy
% 45 = Generic Parameter-Sensitivity simulation for continuous reproduction (sequential, set size 4)
% 46 = Generic Parameter-Sensitivity simulation for continuous reproduction (simultaneous, set size 6, fit MM and SDM)
% 47 = Generic Parameter-Sensitivity simulation for change detection (simultaneous, set-size 6)

% 50 = SetsizeCD from Archive 2026.3.rapidConsolidation

saveResults = 1;
Exp = 12;
Setsize = 6;  % default value (can be overwritten later)
fitMM = 1;   % fit mixture model?
fitIMSim = 0; % fit IM?

%%% Experimental Constants/Defaults

E.ntrials = 200;     % number of trials to run per subject and condition
E.nsubj = 100;       % number of subjects
E.ngroups = 1;       % number of groups of subjects
E.material = 1;      % 1 = features on a continuous circular dimension (e.g., color wheel); 2 = highly distinct features; 3 = orientations with 180 degree scale
E.targetDim = 1;     % feature dimension of the target stimuli: 1 = color, 2 = orientation, 3 = spatial location
E.test = 1;          % 1 = continuous reproduction, 2 = change detection (here: set default value, can be overwritten later)
E.context = 1;       % 1 = spatial location, 2 = another feature
E.calibrateAmp = 1;  % level to calibrate amplification factor: 1 = population, 2 = individual
E.maxsetsize = 8;    % maximum set size
E.prestime = 0.5;    % presentation time before onset of another attended stimulus that interrupts consolidation (e.g., another item, or an attention-demanding distractor)
E.ISI = 0;           % inter-item interval (for seq. presentation): time between offset of previous and onset of next stimulus (-> SOA = E.prestime + E.ISI)
E.outsize = 1;       % output size = number of item tested (default: only 1 item tested)
E.forwardrecall = 0; % default: random recall order
E.presentation = 1;  % 1 = simultaneous, 2 = sequential
E.nfeat = 1;         % number of features of each object that need to be remembered
E.layout = 1;        % 1 = spatially distributed on a virtual circle, 2 = all centrally presented
E.PreRetro = 2;      % 1 = pre-cue, 2 = retro-cue
E.cuevalidity = 1;   % default: 100% valid cues
E.CTI = [0, 1, 1, 0.5, 0, 1]; % cue-target interval for no-cue, valid cue, invalid cue, refreshing, delay of response selection, multi-cueing
E.CQI = [0, 1, 1, 0,   1, 1]; % cue-question interval for no-cue, valid cue, invalid cue, refreshing, delay of response selection, multi-cueing
E.RI = 1;            % retention interval up to onset of the cue (default setting)
E.wheel = 1;         % 1 = color-wheel, 2 = grey wheel
E.MaskSOA = 100;     % default: no mask, so the SOA is huge
E.nDistr = [0, 0];   % number of to-be-attended distractors before/after the retro-cue
E.saveResults = saveResults;

%%% Constants of the memory system and the simulations

C.nfeatures = 1;  %number of feature dimensions (default)
C.nloc = 13;      %number of possible object locations (on a virtual circle around fixation)
C.nc = 360;       %number of units to represent color space (or orientation space)
C.nCat = 8;       % number of content categories
C.nLocCat = 8;    % number of context categories
C.binding = 2;    % mechanism of binding-unit selection: 1 = sorting of not-committed units, 2 = thresholding + inhibition of committed units
C.x = pi*(1:C.nc)./180;  % x axis for the distributions of population codes in circular color space / orientation space
C.tstep = 0.05;   % time step for dynamics of FX updating 
C.tstepR = 0.02;  % time step for evidence accumulation at response
C.nsamples = 100;  % number of samples in multinomial accumulator
C.ContentFun = @VonMises;
C.ContextFun = @VonMises;
C.accum = 1; 
C.CDA = 1;         % 1: use number of committed binding units; 2 = use summed weight in weight matrices
C.seqVariant = 2;  % 1 = consolidation and replenishment until strength is reached; 2 = consolid until strength is reached; replenishment until time is over; 3 = both until time is over
C.consolidAttempt = 100; % default: all items are attempted to be consolidated
C.retroCueConsolid = 0;  % use retro-cue to consolidate: 0 = not at all, 1 = only once per item to reach C.strength, 2 = unlimited additional codes with separate sets of binding units
C.changeLocMethod = 2;   % method for change localization: 1 = retrieve features from probed locations, compare to probe stimuli (sequential); 2 = retrive locations from stimuli, compare to probed locations (parallel)
C.fullArrayBallistic = 0; % 0 = ballistic consolidation applies only to ongoing consolidation process; 1 = ballistic applies to entire array
C.eraseFXbyCue = 0;       % 0 = retro-cue does not erase FX; 1 = retro-cue erases FX (needed for teasing apart retro-cue mechanisms)

%%% Parameters

P.kappaf_feat = 25;  % precision of original stimuli (in the sensory layer), which is also the feature precision in the focus of attention, for content features
P.kappa_feat = 25;   % mean precision of categories, for content features
P.kappaf_ctx = 25;   % precision of original stimuli, and the focus of attention, for context (needs to be fairly high, otherwise CW intrusion becomes too big)
P.kappa_ctx = 25;
P.kappaCatSD = 3;    % 3 SD of precision values of categories (variability across categories)
P.mCatSD = 5;        % 5 SD of deviation of category center from equal spacing
P.delta = 0.8;       % proportion of committed binding units that remain committed, and weights that remain, upon encoding of each new item
P.pMax = 1.0;        % the initial proportion of binding units recruited 
P.pBase = 0.4;       % .30 minimal (base) strength of bindings (lower asymptote)
P.keepFocus = 0.3;   % probability of keeping the last-presented item in the FoA until test
P.a = 0.1;           % strength of item memory - implemented as "C.locationnoise" in CreateStimuli: all location cues receive some baseline activation
P.nb = 100;          % number of units in the binding layer
P.nbNorm = sqrt(P.nb); % normalization constant depends on mean P.nb, not on individual P.nb (and not on manipulation of P.nb in simulation 33)
P.maskWindow = 0.05;  % mean of time window within which a mask or a cue is integrated with the current feature Map
P.maskWindowSD = 0.75; % SD (as porportion of mean) of time window of integration
P.SDstrengthFX = 0.1; % SD of encoding strength into FX
P.stimDrive = 3;     % stimulus drive multiplied with input in the differential equation for the dynamics of FX
P.selfactFX = 1;     % self-activation of FX
P.inhibFX = 0.0025;   % 0.002 global inhibition in FX that causes decay
P.asyFX = 5;         % asymptote for activation of units in feature maps
P.IOR = 0.2; 
P.eraseFX = 0.2;     % degree to which FX is erased by onset of a new attended stimulus (1 = not at all, 0 = completely)
P.cRate = 10;        % rate of short-term consolidation (gain in strength of bindings)
P.rRate = 4;         % rate of release of BP units
P.cRateFactor = 1;   % proportional reduction of cRate for Ricker's dots on a ring
P.cRateSD = 0.5;     % SD of consolidation rates (as proportion of mean)
P.cStrength = 0.9;   % proportion of maximal strength that consolidation aims for - when that strength is reached, consolidation stops
P.cBallistic = 0.5;  % probability of consolidation being ballistic
P.inhibB = 3;        % inhibition of committed binding units, in SD units of the binding unit activation
P.filter = [0.05, 0.05, 0.05, 0.05]; % strength of encoding of the test display (colorwheel or probe) when attended (with probability P.eraseFX) 
P.rad1 = 0.7;        % proportion of radius of memory array to radius of color wheel (for computation of color-wheel interference as a function of distance between wheel and target location)
P.outputinterference = 0; % proportion of reduction of W
P.wnoise = 0.12;      % rate at which noise variance added to W increases with time (in seconds) 
P.cueingStrength = 1;     % amount of strengthening by re-encoding in response to retro-cue (0 = none)
P.removalThreshold = 0.3; % binding units with abs(strength) below the threshold are removed - now expressed as proportion of the maximal absolute retrieved binding strength
P.removalTau = 0.8;  % threshold for the logistic translating cue validity into removal strength
P.removalGain = 10;  % gain for the logistic translating cue validity into removal strength
P.inhib = 0;         % global inhibition of activation during retrieval
P.cuerate = 5;       % rate of using the cue
P.dnoise = 1;        % SD of noise added to each accumulator in recall/recollection of a feature
P.driftnoise = 1;    % SD of noise added to each accumulator for recognition decision
P.boundary = [30, 10]; % boundary for retrieval of a feature / for recognition decision
P.sz = 0;             % starting point variability for yes/no accumulators for recognition
P.kappacrit = 1;      % proportion of kappa_feat: meta-cognitive estimate of average precision -> used in Bayesian optimal decision rule for same-change decision in Change Detection

C.indVar = {'nb', 'dnoise', 'delta', 'pBase', 'kappa_feat', 'kappaf_feat', 'kappa_ctx', 'kappaf_ctx',  ...
           'eraseFX', 'inhibFX', 'cRate', 'rRate', 'wnoise', 'IOR', 'filter(1)', 'driftnoise'};  % parameters to be varied in individual-differences simulation
       
%             nb    dnoise delta pBase  k_f   kf_f  k_c   kf_c  eraseFX inhibFX cRate rRate wnoise IOR f(1) drnoise    
C.maxIndVar = [500,   5,    1,   0.9,    30,   30,   30,   50,    1,     0.1,    20    20    1      1   1    5];   % max. value of parameters varied in individual-differences simulation
C.SDfactor =  [0.25,  0.25, 0.25, 0.25,  0.25  0.25, 0.25, 0.25,  0.25,  0.25,   0.25  0.25  0.25  0.25 0.25 0.25]; % SD as fraction of mean
C.logistVar = [0      0     1     1      0     0     0     0      1      0       0     0     0      1    1   0];    % whether or not the parameter's individual differences are normal or on a logit scale
C.nullVar =   [NaN,   0,    1     0      0     0     0     0      0      0       NaN   NaN   0      0    0   0];    % value of the parameter that neutralizes an effect -> don't create individual differences because then the values depart from the null value!
C.groupVar = ['none'];                                                                               % grouping of participants in individual-differences simulation - max. one parameter name as string variable!
C.maxGroupVar = repmat(inf, 1, length(C.indVar)); 

if model==1, Model = @IMSim; end          % depending on the model chosen, define Model as the function to be used for simulating data

% Choose a function to run the experiment selected
if Exp == 1, D = SetsizeSPC(Model, 1, Setsize, 0); end  % sequential presentation, continuous reproduction with serial-position effects
if Exp == 2, D = SetsizeSPC(Model, 2, Setsize, 0); end  % sequential presentation, continuous reproduction with serial-position effects
if Exp == 3, D = SetsizeSerialRecall(Model, Setsize); end
if Exp == 4, D = SimSeqAlphaCDA(Model, Setsize); end % sequential or simultaneous presentation, CDA and Alpha power suppression
if Exp == 5, D = SetsizeRI(Model, 1); end  % set size and retention-interval variation (2nd argument: Experiment: 1 = Pertzov et al., 2017; 2 = Tomic & Bays, 2024)
if Exp == 6, D = SimSeq(Model, fitMM); end % sequential/simultaneous encoding of 2 objects with 2 features
if Exp == 7, D = SimSeqPresentationRate(Model, P.cStrength, 1, fitMM); end % simultaneous encoding vs. sequential encoding with varying presentation rates (2nd parameter: consolidation rate; 3rd parameter: forward recall?)
if Exp == 8, D = SimSeqPresentationRate(Model, 0.6, 1, fitMM); end  % with P.cStrength for Prolific participants
if Exp == 9, P.cStrength = 0.6; D = TwoArrayISI; end    % two successive arrays with varying set sizes, varying inter-array interval, with P.cStrength for Prolific participants
if Exp == 10, D = Consolidation(Model, fitMM); end % consolidation time with SOA variation
if Exp == 11, D = SetsizeMaskSOA(Model, fitMM); end  % Bays et al. (2011)
if Exp == 12, D = Masking(Model, fitMM); end  % Agaoglu et al., (2015)
if Exp == 13, D = SetsizeIndDiff(Model, 0); end %Continuous reproduction, individual differences and CDA
if Exp == 14, D = SetsizeCTF(Model, 0, 0); end % Continuous reproduction, channel tuning functions
if Exp == 15, D = SetsizeTrackNeuralSignals(1); end  % argument: 1 = simultaneous, 2 = sequential
if Exp == 16, D = SetsizeTrackNeuralSignals(2); end  % argument: 1 = simultaneous, 2 = sequential
if Exp == 17, D = MultiFeatureCDA(Model, Setsize); end  % Variation of number of features and setsize
if Exp == 18, D = SetsizeCueing(Model, 1, fitMM, fitIMSim); end  % Continuous reproduction, Pre-cue
if Exp == 19, D = SetsizeCueing(Model, 2, fitMM, fitIMSim); end  % Continuous reproduction, Retro-cue
if Exp == 20, D = CueTargetInterval(Model, 6, 0, 0); end  % Souza et al., 2016
if Exp == 21, D = WheelAttraction(Model, Setsize, fitMM, fitIMSim); end % Continuous reproduction, retro-cue and wheel attraction
if Exp == 22, D = Refreshing(Model, Setsize, fitMM, fitIMSim); end  % Continuous reproduction, guided refreshing
if Exp == 23, D = Removal(Model, 2, 0, 0); end  % Woodman & Williams (2012)
if Exp == 24, D = Removal(Model, 4, 0, 0); end  % Gunseli et al (2015)
if Exp == 25, D = RetroCueDecayInterference(Model, 5, 0, 0); end % Hautekiet & Oberauer (2026)
if Exp == 26, D = DoubleCueCTF(Model); end
if Exp == 27, D = InterruptCTF; end  % van Moorselaar et al. (2017)
if Exp == 28, D = SetsizeCueingCD(Model); end  % CD for set-size and retro-cue manipulation
if Exp == 29, D = SetsizeDeltaCD(Model); end  % CD for set-size and degree-of-change manipulation
if Exp == 30, D = Reloading(Model); end % CD for retro-cue and re-loading experiment
if Exp == 31, D = DelayRS(Model); end  % CD for retro-cue and delay of response selection
if Exp == 32, D = MultiCueIntrusion(Model); end  % 2-cues (last always valid), with intrusion probes sometimes matching the first-cued item
if Exp == 33, D = MultiCueABA(Model, 1:2); end  % 3-cues (last always valid), with CBA vs. ABA cueing sequence; second argument: vector of tasks
if Exp == 34, D = SensoryMemoryCD(Model); end  % CD with varying SOA from array to probe
if Exp == 35, D = ROC(Model, 3); end  % reconstruction of ROC curves from change localization with variable response set size. Second parameter = probe type of change
if Exp == 36, D = DualTaskConsolidation(1); end  % Nieuwenstein & Wyble (2015); argument = feature overlap between memory and decision stimuli
if Exp == 37, D = DualTaskSetsizePRP(0); end  % Stevanovski & Jolicoeur (2007); argument = feature overlap between memory and decision stimuli
if Exp == 38, D = DiscreteWholeReport(Model); end    % Adam et al. (2017, APP)
if Exp == 39, D = SetsizeRI(Model, 2); end  % set size and retention-interval variation (2nd argument: Experiment: 1 = Pertzov et al., 2017; 2 = Tomic & Bays, 2024)



if Exp == 40, D = RetroCueSeparateMechanisms(Model, [1:7], 1:2, 1:3, 0); end  % Retro-cue exploration. Arguments are Mechanisms, Tasks (1=CR, 2=CD), Cueing conditions (1=neutral, 2=valid, 3=invalid)
if Exp == 41, D = RetroCueFullDesign(Model, 1, C.indVar, fitMM); end  % second argument = Tasks (1=CR, 2=CD)
if Exp == 42, D = RetroCueStrength(Model, fitMM); end  % Retro-cue exploration
if Exp == 43, D = SetsizeAlpha(@IMSimAlpha, 8); end
if Exp == 44, NbindingCapacity(Model); end
if Exp == 45, D = ParameterSensitivity(Model, 'dnoise', [1:5]); end
if Exp == 46, D = ParameterSensitivity2(Model, 'a', [0, 0.05, 0.1, 0.2, 0.3, 0.4]); end
if Exp == 47, D = ParameterSensitivityCD(Model, 'nCat', [8, 12, 16, 20, 28]); end

if Exp == 50, E.test = 2; E.wheel = 0; SetsizeCD(Model); end  % CD for retro-cue and set-size manipulation