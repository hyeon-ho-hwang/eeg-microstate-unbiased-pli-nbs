% Reduced, deterministic end-to-end test of both statistical branches.
runSyntheticStatistics();

function runSyntheticStatistics()
priorPath = path;
priorRng = rng;
restorePath = onCleanup(@() path(priorPath));
restoreRng = onCleanup(@() rng(priorRng));
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'matlab','statistics'));
rootDir = tempname;
mkdir(rootDir);
rng(99,'twister');
n=24; groups={'HC','MDD','BD','SZ'}; bands={'TH','AT','BT'};
ID = 'Synth'+string((1:n)');
Group = repelem((0:3)',6);
Education = 10+rand(n,1)*8;
D=table(ID,Group,Education);
labels='ABCDE';
coverage=rand(n,5); coverage=100*coverage./sum(coverage,2);
for i=1:5
    D.(['MeanDuration_' labels(i)]) = 95 + 40.*Group + 15*rand(n,1);
    D.(['MeanOccurrence_' labels(i)]) = coverage(:,i)*10./D.(['MeanDuration_' labels(i)]);
    D.(['Coverage_' labels(i)]) = coverage(:,i);
end
dd=fullfile(rootDir,'demographic_data.xlsx');
writetable(D,dd,'Sheet','demographic');
for g=1:4
    idx=(Group==g-1);
    fileName=fullfile(rootDir,['microstate_PLI_pooledUnbiasedPLI2_' groups{g} '.xlsx']);
    for k=1:3
        for i=1:5
            vals=rand(6,6)*0.2;
            if k==3 && i<=3
                vals(:,1:3)=0.24*(g-1)+0.1*vals(:,1:3);
            end
            T=array2table(vals,'VariableNames',{'A-B','A-C','A-D','B-C','B-D','C-D'});
            T=addvars(T,ID(idx),'Before',1,'NewVariableNames','ID');
            writetable(T,fileName,'Sheet',[bands{k} '_MS' num2str(i)]);
        end
    end
end
cfg=run_microstate_pli_npcnbs(rootDir,99,4);
res=load(cfg.outputMatFile);
assert(numel(res.pliResults.omnibusContextResults)==15)
assert(numel(res.microResults)==15)
assert(numel(res.microPairwiseResults)>=30)
assert(numel(res.pliResults.componentMaskPosthocResults)>=6)
assert(numel(res.pliResults.edgeMaskPosthocResults)>=18)
assert(all([res.microResults.PPermutation] <= [res.microResults.QFDR]+eps))
assert(all([res.pliResults.bandOmnibusResults.NPCPermutationP_Uncorrected] <= [res.pliResults.bandOmnibusResults.MaxT_FWER_P_acrossBands]+eps))
% Independently verify the first F and t statistics by fitting nested OLS models.
y = D.MeanDuration_A;
Z = [ones(n,1), Education];
X = [Z, Group==1, Group==2, Group==3];
beta = X \ y;
mse = sum((y-X*beta).^2)/(n-size(X,2));
fRef = (sum((y-Z*(Z\y)).^2)/mse - (n-size(X,2))) / 3;
variance = (X' * X) \ [0;0;1;0;0];
tRef = -beta(3)/sqrt(mse*variance(3));
assert(abs(res.microResults(1).F-fRef) < 1e-8);
assert(abs(res.microPairwiseResults(1).T-tRef) < 1e-8);
out=D; out.ID(4)=out.ID(6);
otherDir = tempname;
mkdir(otherDir);
for g = 1:4
    source = fullfile(rootDir,['microstate_PLI_pooledUnbiasedPLI2_' groups{g} '.xlsx']);
    copyfile(source,otherDir);
end
dd = fullfile(otherDir,'demographic_data.xlsx');
writetable(out,dd,'Sheet','demographic');
try
    run_microstate_pli_npcnbs(otherDir,3,4); error('Expected a duplicate ID error.')
catch ME
    assert(strcmp(ME.identifier,'Microstate:DuplicateID'),ME.message)
end
D.Education=Group+12;
writetable(D,dd,'Sheet','demographic');
try
    run_microstate_pli_npcnbs(otherDir,3,4); error('Expected a rank deficiency error.')
catch ME
    assert(strcmp(ME.identifier,'Microstate:Design'),ME.message)
end
fprintf('Verified 24 synthetic observations, 15 contexts, 99 permutations, %d component and %d edge contrasts.\n', ...
    numel(res.pliResults.componentMaskPosthocResults), numel(res.pliResults.edgeMaskPosthocResults));
fprintf('Synthetic input and output folders: %s and %s\n',rootDir,otherDir);
end
