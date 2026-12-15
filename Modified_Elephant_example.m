% ELEPHANT IMAGE RESTORATION: SIX METHODS
%
% All methods solve the same noise-free problem Bq = Aq*Xq.

%
% Tolerance policy:
%   QTFM pinv: explicit tolA.
%   QTFM SVD and Complex SVD: shared tolW.
%   QTFM FR and Complex FR: shared tolPivot.
%   FR reduced matrices: individual default cutoffs, tolReduced = [].
%
% Reported measures:
%   RR   : relative RGB reconstruction error BEFORE clipping.
%   PSNR : pooled RGB PSNR AFTER clipping to [0,1], peak value 1.
%   SSIM : mean channel-wise SSIM AFTER clipping, dynamic range 1.
%   Time : elapsed time for restoration operator construction and G*Bq.
%
% Timing: one execution per method, fixed order, no warm-up.
% Tolerance preparation, metrics and image saving are outside timing.
%
% Output folder: Elephant_Comment1_Results

clc;
clear;
close all;

%% 1. File locations

scriptDir = fileparts(mfilename('fullpath'));

inputFile = fullfile(scriptDir,'Input_images','elephant.png');
outdir = fullfile(scriptDir,'Modified_Elephant_example_Results');

if ~exist(outdir,'dir')
    mkdir(outdir);
end

%% 2. Read the original image

Original = im2double(imread(inputFile));
[height,width,channels] = size(Original);

if channels ~= 3 || height ~= 2482 || width ~= 3374
    error('Use the original RGB Elephant image with size 2482-by-3374.');
end

normOriginal = norm(Original(:));

if normOriginal == 0
    error('RR is undefined for an identically zero original image.');
end

imwrite(Original,fullfile(outdir,'Elephant_original.png'));

%% 3. Construct the blurring matrix

sigma = 3;
r = 3;
s = 3;
p = 34;
q = 73;

if height ~= p*q
    error('Image height must equal p*q = %d.',p*q);
end

% Original kernel definitions, without additional normalization.
B1 = generateB1(p,sigma,r);
B2 = generateB2(q,s);

H = kron(B1,B2);

Ai = H;
Aj = -0.5*H;
Ak = -0.5*H;

% Original pure quaternion image.
Xq = quaternion(zeros(height,width), ...
    Original(:,:,1),Original(:,:,2),Original(:,:,3));

% Quaternion blurring matrix and its complex components.
Aq = quaternion(zeros(size(H)),Ai,Aj,Ak);

Ac1 = complex(zeros(size(H)),Ai);
Ac2 = complex(Aj,Ak);

% Noise-free observation: retain all four components.
Bq = Aq*Xq;

% RGB preview only; reconstruction uses full, unclipped Bq.
BlurredRaw = cat(3,Bq.x,Bq.y,Bq.z);
BlurredDisplay = max(0,min(1,BlurredRaw));

imwrite(BlurredDisplay,fullfile(outdir,'Elephant_blur.png'));

clear Xq B1 B2 H Ai Aj Ak;

%% 4. Tolerances: computed outside timing

[rankA,tolA,singularA] = quaternion_rank(Aq,[]);

% Section 5.1: weak zero-order regularization for noise-free data.
% min_Z ||Aq*Z-Bq||_F^2 + lambda*||Z||_F^2.
% Parameter preparation uses the existing external rank diagnostic.
% The Tikhonov routine recomputes its full SVD inside the timer.
alpha = 1e-10;
lambda = alpha*max(singularA)^2;
pivotQ = NaN;
pivotC = NaN;
fprintf('Tikhonov alpha = %.12e, lambda = %.12e\n',alpha,lambda);

W = Aq'*Aq*Aq';
[rankW,tolW] = quaternion_rank(W,[]);

magA = hypot(abs(Ac1),abs(Ac2));

tolPivot = max(size(Aq))*eps(class(magA))*max(magA(:));
tolReduced = [];

clear W magA;

%% 5. Storage

methodNames = {
    'QTFM_pinv'
    'QTFM_SVD'
    'Complex_SVD'
    'QTFM_FR'
    'Complex_FR'
    'Tikhonov'
};

imageNames = {
    'Elephant_pinv.png'
    'Elephant_QSVD.png'
    'Elephant_CSVD.png'
    'Elephant_QFR.png'
    'Elephant_CFR.png'
    'Elephant_Tikhonov.png'
};

num_methods = numel(methodNames);
num_trials = 1;

Elapsed = NaN(num_methods,1);
PSNR_RGB = NaN(num_methods,1);
SSIM_RGB = NaN(num_methods,1);
RR = NaN(num_methods,1);

TrialTimes = NaN(num_trials,num_methods);

RestoredImages = cell(num_methods,1);
RawRGB = cell(num_methods,1);

Status = repmat({'not run'},num_methods,1);
Failure = repmat({''},num_methods,1);

%% 6. Compute the six restorations

for method = 1:num_methods

    fprintf('\nRunning %s...\n',methodNames{method});

    try
        for trial = 1:num_trials

            timer = tic;

            switch method

                case 1
                    G = pinv(Aq,tolA);

                case 2
                    G = QTFM_pinv_compute(Aq,tolW);

                case 3
                    G = Complex_pinv_compute(Ac1,Ac2,tolW);

                case 4
                    [G,pivotQ] = QTFM_pinv_compute_FR( ...
                        Aq,tolPivot,tolReduced);

                case 5
                    [G,pivotC] = Complex_pinv_compute_FR( ...
                        Ac1,Ac2,tolPivot,tolReduced);

                case 6
                    G = tikhonov_operator(Aq,lambda);

                otherwise
                    error('Unknown method index.');
            end

            Xrec = G*Bq;

            TrialTimes(trial,method) = toc(timer);

        end

        Elapsed(method) = mean(TrialTimes(:,method));

        % Extract the reconstructed RGB channels.
        raw = cat(3,Xrec.x,Xrec.y,Xrec.z);
        scalarPart = Xrec.s;

        if any(~isfinite(raw(:))) || any(~isfinite(scalarPart(:)))
            error('The reconstruction contains nonfinite values.');
        end

        % RR: relative RGB reconstruction error BEFORE clipping.
        rawDifference = raw-Original;
        RR(method) = norm(rawDifference(:))/normOriginal;

        % Clip RGB values for PSNR, SSIM and image display.
        restored = max(0,min(1,raw));

        % PSNR: pooled RGB MSE, peak intensity 1.
        difference = restored-Original;
        mseRGB = mean(difference(:).^2);

        if mseRGB == 0
            PSNR_RGB(method) = Inf;
        else
            PSNR_RGB(method) = 10*log10(1/mseRGB);
        end

        % SSIM: mean of three channel-wise values.
        channelSSIM = zeros(1,3);

        for channel = 1:3
            channelSSIM(channel) = ssim( ...
                restored(:,:,channel), ...
                Original(:,:,channel), ...
                'DynamicRange',1);
        end

        SSIM_RGB(method) = mean(channelSSIM);

        RawRGB{method} = raw;
        RestoredImages{method} = restored;

        imwrite(restored,fullfile(outdir,imageNames{method}));

        Status{method} = 'completed';

    catch ME

        Status{method} = 'failed';
        Failure{method} = ME.message;

        % Do not report partial results as successful.
        Elapsed(method) = NaN;
        PSNR_RGB(method) = NaN;
        SSIM_RGB(method) = NaN;
        RR(method) = NaN;

        warning('ElephantRestoration:MethodFailure', ...
            '%s failed: %s',methodNames{method},ME.message);

    end

    % Checkpoint completed rows outside timing, including any failures.
    kDone = 1:method;
    partial = table(methodNames(kDone(:)),Elapsed(kDone(:)), ...
        PSNR_RGB(kDone(:)),SSIM_RGB(kDone(:)),RR(kDone(:)),Status(kDone(:)), ...
        'VariableNames',{'Method','Elapsed_s','PSNR_dB','SSIM','RR','Status'});
    writetable(partial,fullfile(outdir,'Elephant_progress.csv'));
    clear G Xrec raw restored scalarPart difference rawDifference;

end

%% 7. Display and save the four reported measures

Results = table(methodNames,Elapsed,PSNR_RGB,SSIM_RGB,RR, ...
    'VariableNames', ...
    {'Method','Elapsed_s','PSNR_dB','SSIM','RR'});

disp(Results);
fprintf('rank(A)=%d, rank(W)=%d, QTFM_FR=%g, Complex_FR=%g\n', ...
    rankA,rankW,pivotQ,pivotC);
if any(~strcmp(Status,'completed'))
    warning('Some methods failed. Review Elephant_results.txt before reporting.');
end

writetable(Results,fullfile(outdir,'Elephant_results.csv'));

% Preserve numerical results and the full observation.
ObservedScalar = Bq.s;

save(fullfile(outdir,'Elephant_results.mat'), ...
    'Results','TrialTimes','num_trials','methodNames', ...
    'Original','BlurredRaw','ObservedScalar', ...
    'RestoredImages','RawRGB','Status','Failure', ...
    'tolA','tolW','tolPivot','tolReduced', ...
    'alpha','lambda','pivotQ','pivotC','singularA', ...
    'rankA','rankW','p','q','sigma','r','s','-v7.3');

%% 8. Save an aligned text table

fid = fopen(fullfile(outdir,'Elephant_results.txt'),'w');

if fid < 0
    error('Cannot open the results text file.');
end

fprintf(fid,'ELEPHANT IMAGE RESTORATION: SIX METHODS\n');
fprintf(fid,'Image size: %d-by-%d\n',height,width);
fprintf(fid,'Noise-free observation: Bq = Aq*Xq.\n');

fprintf(fid,'p=%d, q=%d, sigma=%g, r=%d, s=%d\n', ...
    p,q,sigma,r,s);

fprintf(fid,'Tikhonov alpha = %.12e, lambda = %.12e\n',alpha,lambda);
fprintf(fid,'SVD diagnostics: rank(A)=%d, rank(W)=%d\n',rankA,rankW);
fprintf(fid,'Accepted pivots: QTFM_FR=%g, Complex_FR=%g\n',pivotQ,pivotC);
fprintf(fid,'\nTolerance policy:\n');
fprintf(fid,'QTFM pinv tolA: %.12e\n',tolA);
fprintf(fid,'Shared SVD tolW: %.12e\n',tolW);
fprintf(fid,'Shared FR tolPivot: %.12e\n',tolPivot);
fprintf(fid,'FR reduced cutoffs: individual defaults.\n');

fprintf(fid,'\nTiming includes restoration operator construction and G*Bq.\n');
fprintf(fid,'Repetitions: %d; fixed order; no warm-up.\n',num_trials);

fprintf(fid,'RR: relative RGB error before clipping.\n');
fprintf(fid,'PSNR: pooled RGB MSE after clipping; peak intensity 1.\n');
fprintf(fid,'SSIM: mean channel-wise SSIM after clipping.\n');
fprintf(fid,'Blurred PNG: clipped RGB preview of the observation.\n\n');

fprintf(fid,'%-16s %16s %16s %16s %16s\n', ...
    'Method','Elapsed(s)','PSNR(dB)','SSIM','RR');

fprintf(fid,'%s\n',repmat('-',1,84));

for method = 1:num_methods
    fprintf(fid,'%-16s %16.6e %16.6f %16.6f %16.6e\n', ...
        methodNames{method}, ...
        Elapsed(method), ...
        PSNR_RGB(method), ...
        SSIM_RGB(method), ...
        RR(method));
end

for method = 1:num_methods
    if strcmp(Status{method},'failed')
        fprintf(fid,'\nFAILED: %s\n%s\n', ...
            methodNames{method},Failure{method});
    end
end

fprintf(fid,'\nMATLAB: %s\nPlatform: %s\n',version,computer);

fclose(fid);

%% 9. Display and save a comparison figure

fig = figure('Color','w');

tiledlayout(2,4,'TileSpacing','compact','Padding','compact');

nexttile;
imshow(Original);
title('Original');

nexttile;
imshow(BlurredDisplay);
title('Observation RGB preview');

for method = 1:num_methods

    nexttile;

    if strcmp(Status{method},'completed')
        imshow(RestoredImages{method});
    else
        axis off;
        text(0.1,0.5,'Method failed');
    end

    title(methodNames{method},'Interpreter','none');

end

exportgraphics(fig,fullfile(outdir,'Elephant_comparison.png'), ...
    'Resolution',300);

fprintf('\nResults and images saved in:\n%s\n',outdir);

%% Local functions: original blur kernels

function B1 = generateB1(p,sigma,r)

B1 = zeros(p,p);

for i = 1:p
    for j = 1:p
        if abs(i-j) <= r
            B1(i,j) = exp(-(i-j)^2/(2*sigma^2)) ...
                /(sigma*sqrt(2*pi));
        end
    end
end

end

function B2 = generateB2(q,s)

B2 = zeros(q,q);

for i = 1:q
    for j = 1:q
        if abs(i-j) <= s
            B2(i,j) = 1/(2*s-1);
        end
    end
end

end

function G = tikhonov_operator(A,lambda)
% Zero-order Tikhonov filter for a quaternion matrix.
% If A = U*S*V', use V*diag(d./(d.^2+lambda))*U'.
% All singular values enter the filter. No hard rank cutoff is used.
if ~isscalar(lambda) || ~isreal(lambda) || ~isfinite(lambda) || lambda <= 0
    error('The Tikhonov penalty coefficient must be positive and finite.');
end

[m,n] = size(A);
[U,S,V] = svd(A);
k = min(m,n);
idx = sub2ind([m,n],1:k,1:k);
d = S(idx);
d = d(:);
F = zeros(n,m);
F(sub2ind([n,m],1:k,1:k)) = d./(d.^2 + lambda);
G = V*F*U';
end
