% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ NormalizedMS ] = O_UnitNormMS( WhichModes, ModeShape)
%UNTITLED9 Summary of this function goes here
%   Detailed explanation goes here
TotalModes=numel(WhichModes);
 Dof_nos=size(ModeShape,1);
 NormalizedMS=zeros(Dof_nos,TotalModes);
for i=1:TotalModes
    NormalizedMS(:,i)=ModeShape(1:Dof_nos,WhichModes(i))./max(abs(ModeShape(1:Dof_nos,WhichModes(i))));
end    

end

