% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ CovMat ] = NoiseCovariance( OnlyNoise )

%% 10000 X 2

CovMat=zeros(size(OnlyNoise,2));

for i=1:size(OnlyNoise,2)
    for j=1:size(OnlyNoise,2)
        CovMat(i,j)=mean(OnlyNoise(:,i).*OnlyNoise(:,j));
    end
end


end

