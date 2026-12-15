function D = SetsizeRI(Model, Experiment)
% Simulation of Set-size and retention-interval effects in continuous
% reproduction: 
% Experiment = 1: Pertzov et al., 2017
% Experiment = 2: Tomic & Bays, 2024

global P
global E
global C

if Experiment == 1
    Setsizes = [1, 2, 4, 6]; % Set sizes in Pertzov et al., 2017
    RI = [0.1, 1, 2, 3]; % Delays in Pertzov et al., 2017
    E.material = 3; % orientations
    E.wheel = 1;
end
if Experiment == 2  % Tomic & Bays, 2024, eLIFE
    Setsizes = [1, 4, 10];
    RI = [0, 0.1, 0.2, 0.4, 1.0];
    E.material = 3; 
    E.wheel = 0; 
    E.prestime = 0.2;
end

E.maxsetsize = max(Setsizes); 
E.material = material;   
if nargin < 3, E.material = 3; end % default: oriented bars, as in Pertzov et al., 2017

% Calibrate amplification factor on population level, if desired
if E.calibrateAmp == 1
    CreateStimuli;
    CreateMapping(1);
end

% generate parameters with individual differences
ParX = CreateIndDiff; 

% initialize parameters of mixture model, IM, observed mean Deviation

Mdevobs = NaN(E.nsubj, length(RI), E.maxsetsize);  % mean observed deviation of responses from target feature for subjects, RI conditions, and set size
Mrt = NaN(E.nsubj, length(RI), E.maxsetsize);      % mean RT
Mwact = NaN(E.nsubj, length(RI), E.maxsetsize);       % mean activation in the binding weight matrix

tcount = 1; %trial count

for id = 1:E.nsubj

    % extract parameter values for each subject - for those parameters that vary between subjects
    for ii = 1:length(C.indVar)
        eval(['P.', C.indVar{ii}, ' = ParX(id, ii);']); 
    end
    
    % for each subject, create stimuli, and an individual set of feature categories, and the corresponding mappings
    CreateStimuli;
    CreateMapping(E.calibrateAmp==2);
    
    for setsize = Setsizes
        
        % Initialize container vectors
        fdistance = zeros(1,E.ntrials);  % feature distance between response and target
        rt = zeros(1,E.ntrials);         % response time
        wact = zeros(1,E.ntrials);       % activation (summed strength of bindings) of binding weight matrix
        
        for ri = 1:length(RI)  % 
            
            E.RI = RI(ri);
            
            for trial = 1:E.ntrials
                
                output = Model(P, setsize, 1);   % here the model is run!
                
                rt(trial) = output.rt;            % response time
                if E.material == 3
                    fdist(1) = wrap(output.response-output.F(1), 180);   %calculate distance between response and first orientation of a bar
                    fdist(2) = wrap(output.response-(output.F(1)+180), 180);   %calculate distance between response and second (opposite) orientation of the bar
                    fdistance(trial) = fdist(find(abs(fdist) == min(abs(fdist)),1)); 
                else
                    fdistance(trial) = wrap(output.response-output.F(1), 180);   %calculate distance between response and true feature in feature space (degrees!)
                end
                wact(trial) = sum(sum(output.wx)); % sum of activation in weight matrix -> CDA?
                tcount = tcount+1;   % trial counter is incremented
                
            end
            
            Mdevobs(id, ri, setsize) = mean(abs(fdistance));  %mean deviation (averaged over trials)
            Mrt(id, ri, setsize) = mean(rt);
            Mwact(id, ri, setsize) = mean(wact);
                       
            disp('    ID        RI        Setsize   Error ');
            disp([id, E.RI, setsize, Mdevobs(id, ri, setsize)]);

        end % for ri
    end %for setsize
        
end  % for ID

% Plot Mean(Deviation) as functions of set size

legendtext = vec2legend(1:E.maxsetsize);

% Stand-Alone Figure of Errors
PreFigure;
plotvector = squeeze(mean(Mdevobs,1));
plot(RI, plotvector);
PostFigure([0,max(RI)+0.5, 0, 1.05*max(max(plotvector))], 'RI', 'Deviation (Deg)', [], legendtext);

% Stand-Alone Figure of RTs
PreFigure;
plotvector = squeeze(mean(Mrt,1));
plot(RI, plotvector);
PostFigure([0,max(RI)+0.5, 0, 1.05*max(max(plotvector))], 'RI', 'RT', [], legendtext);

D.Mdevobs = Mdevobs;
D.Mrt = Mrt; 

% % plot individual RI effect as a function of wheel interference, strengthening, and removal criterion
% CueBenefit = squeeze(mean(Mdevobs(:,1,:),3)) - squeeze(mean(Mdevobs(:,2,:),3));  % neutral - valid
% PreFigure;
% subplot(2,2,1);
% plot(ParX(:, find(strcmp(indVar, 'cwinter'))), CueBenefit, 'o');
% PostFigure([0, 0.1, 0, 20], 'Color Wheel Interference', 'Cue Benefit');
% subplot(2,2,2);
% plot(ParX(:, find(strcmp(indVar, 'strengthening'))), CueBenefit, 'o');
% PostFigure([0, 0.25, 0, 20], 'Strengthening', 'Cue Benefit');
% subplot(2,2,3);
% plot(ParX(:, find(strcmp(indVar, 'removalTau'))), CueBenefit, 'o');
% PostFigure([0.5, 1, 0, 20], 'Removal Threshold', 'Cue Benefit');
% 
% % plot individual invalid-ri cost as a function of wheel interference, strengthening, and removal criterion
% CueCost = squeeze(mean(Mdevobs(:,1,2:E.maxsetsize),3)) - squeeze(mean(Mdevobs(:,3,2:E.maxsetsize),3));  % neutral - invalid
% PreFigure;
% subplot(2,2,1);
% plot(ParX(:, find(strcmp(indVar, 'cwinter'))), CueCost, 'o');
% PostFigure([0, 0.1, -30, 20], 'Color Wheel Interference', 'Cue Cost');
% subplot(2,2,2);
% plot(ParX(:, find(strcmp(indVar, 'strengthening'))), CueCost, 'o');
% PostFigure([0, 0.25, -30, 20], 'Strengthening', 'Cue Cost');
% subplot(2,2,3);
% plot(ParX(:, find(strcmp(indVar, 'removalTau'))), CueCost, 'o');
% PostFigure([0.5, 1, -30, 20], 'Removal Threshold', 'Cue Cost');

%%% Save results
if E.saveResults == 1
    fid = fopen([pwd(), '\dat\IMSim.SetsizeRI.dat'], 'w');
    for id = 1:E.nsubj
        for setsize = 1:E.maxsetsize
            for ri = 1:length(RI)
                fprintf(fid, '%d %d %d %d  ', id, setsize, RI(ri), Mdevobs(id, ri, setsize));
                for ii = 1:length(C.indVar)
                    fprintf(fid, '%d ', ParX(id, ii));
                end                
                fprintf(fid, '\n');
            end
        end
    end
    fclose(fid);
end



