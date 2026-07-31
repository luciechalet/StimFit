function [T2, B1, amp, opt] = StimFitImg_parallel(img,opt)
%   T2 fitting routine with stimulated echo compensation
%   
%   Author: R. Marc Lebel
%   Date:   07/2011
%   
%   Usage:
%   [T2 B1 amp opt] = StimFitImg(img,opt)
%   
%   Input:
%   img: Img to be fit (size: NP x NV x NS x NE)
%   opt: Options structure defined by StimFit_optset (optional)
%   
%   Output:
%   T2:  Decay time (s) (size: NP x NV x NS)
%   B1:  Relative transmit field (au, near unity) (size: NP x NV x NS)
%   amp: Relative amplitude (au) (size: NP x NV x NS)
%   opt: Modified options structure

%%%%% Parallelized Lucie Chalet


%   Check input arguments
if nargin < 1
    error('Function requires at least 1 input');
end
if nargin < 2 || isempty(opt) || ~isstruct(opt)
    opt = StimFit_optset;
end

%   Check options to determine type of fitting
if strcmp(opt.FitType,'nnls')
    warning('StimFitImg:FitType','Switching to non-negative least squares');
    [T2, B1, amp, opt] = StimFitImgNNLS(img,opt);
    return
end

%   Get and store image size, check for consistency
[opt.size(1),opt.size(2),opt.size(3),opt.size(4)] = size(img);
if opt.etl ~= opt.size(4)
    warning('StimFitImg:InconsistentParameters',...
        'opt.etl (=%g) has been modified to match image size (=%g)',opt.etl,opt.size(4));
    opt.etl = opt.size(4);
end


%   Read RF waveform and compute the tip angle distribution
%   Check if RF pulse information is needed
if strcmpi(opt.mode(1),'s')
    disp('Generating RF Waveforms and Computing Slice Profiles');
    opt.RFe = getRF(opt.RFe,opt.Nrf,opt.Dz,opt.Nz,'Select RF waveform (excitation)');
    opt.RFr = getRF(opt.RFr,opt.Nrf,opt.Dz,opt.Nz,'Select RF waveform (refocusing)');
end


%   Check that image is real and double
if ~isreal(img)
    img = abs(img);
    warning('StimFitImg:ComplexImage','Image is complex. Taking absolute value');
end
if isa(img,'single')
    img = double(img);
end

%   Scale image. The fit routine is bounded, so arbitrarily scaled images
%   are not guaranteed to work - we want the signal to be within an order
%   of magnitude (or so) of unity
disp('Scaling Image and Removing Noise Bias');
i1 = img(:,:,:,1);
img = img ./ mean(i1(:));
clear i1

%   Remove noise baseline and define a fitting threshold
%   Estimate noise based on bottom portion of image
%   Threshold is based on noise STD
noise = img(floor(0.95*opt.size(1)):opt.size(1),floor(0.95*opt.size(2)):opt.size(2),:,:);
img = img - mean(noise(:));
if isempty(opt.th) || opt.th == 0
    th = get_threshold(img(:,:,:,opt.th_te),2.5*std(noise(:)));
else
    th = opt.th*std(noise(:));
end
clear noise

%   Compute number of voxels to fit
mask = img(:,:,:,opt.th_te) > th;
mask = all(mask,4);
nTot = sum(mask(:));
if opt.debug && ~(isempty(opt.th) || opt.th == 0)
    montage(reshape(mask,[opt.size(1) opt.size(2) 1 opt.size(3)]));
    title('Mask')
end
clear mask

%% Prepare parallel
img_2d = reshape(img, [], opt.size(4)); % Reshape image for fitting
th_te=opt.th_te;
%   Disable debug if needed
if opt.debug == 1
    opt.debug = 0;
    disp("No debug figures will be displayer in parallel pool.")
end

%   Initialize output variables
switch opt.lsq.Ncomp
    case 1
        T2_2d    = zeros([size(img_2d,1),1]);
        B1_2d    = zeros([size(img_2d,1),1]);
        amp_2d   = zeros([size(img_2d,1),1]);
    case 2
        T2_2d    = zeros([size(img_2d,1) 2]);
        B1_2d    = zeros([size(img_2d,1) 2]);
        amp_2d   = zeros([size(img_2d,1) 2]);
    case 3
        T2_2d    = zeros([size(img_2d,1) 3]);
        B1_2d    = zeros([size(img_2d,1) 3]);
        amp_2d   = zeros([size(img_2d,1) 3]);
end

%   Loop through voxels and fit
disp('Performing Stimulated Echo Compensated Fit');
t0 = tic;
nVox = size(img_2d,1);
parfor i = 1:nVox
    if all(img_2d(i,th_te) > th)
        S = img_2d(i,:);
        [t2i, b1i, ampi] = StimFit(S(:), opt);   
        T2_2d(i,:)  = t2i;
        B1_2d(i,:)  = b1i;
        amp_2d(i,:) = ampi;
    end
end
fprintf('Fit completed in %.1f minutes\n', toc(t0)/60);

%   Save Data
switch opt.lsq.Ncomp
    case 1
        T2 = reshape(T2_2d,[opt.size(1),opt.size(2),opt.size(3)]);
        B1 = reshape(B1_2d,[opt.size(1),opt.size(2),opt.size(3)]);
        amp = reshape(amp_2d,[opt.size(1),opt.size(2),opt.size(3)]);
        save('./StimFit.mat','opt');
    case 2
        T2 = reshape(T2_2d,[opt.size(1),opt.size(2),opt.size(3),2]);
        B1 = reshape(B1_2d,[opt.size(1),opt.size(2),opt.size(3),2]);
        amp = reshape(amp_2d,[opt.size(1),opt.size(2),opt.size(3),2]);
        save('./StimFit_2_Components.mat','opt');
    case 3
        T2 = reshape(T2_2d,[opt.size(1),opt.size(2),opt.size(3),3]);
        B1 = reshape(B1_2d,[opt.size(1),opt.size(2),opt.size(3),3]);
        amp = reshape(amp_2d,[opt.size(1),opt.size(2),opt.size(3),3]);
        save('./StimFit_3_Components.mat','opt');
end

