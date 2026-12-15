% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [Acc_noise] = ResponseCal(Dof_nos,ForceDof,Noise_percen,...
    Mass_global,Stiff_global,Damp_global,Time_step,Duration,Force_amp)

Time_series=(0:Time_step:Duration)';        %time series
Nt=length(Time_series);

%% Impulse function
Forcecal=zeros(Nt,1);           Forcecal(1,1)=Force_amp;

% State transition matrix
Acal=zeros(2*Dof_nos);
Acal(1:Dof_nos,Dof_nos+1:2*Dof_nos)=eye(Dof_nos);
Acal(Dof_nos+1:2*Dof_nos,1:Dof_nos)=-inv(Mass_global)*Stiff_global;
Acal(Dof_nos+1:2*Dof_nos,Dof_nos+1:2*Dof_nos)=-inv(Mass_global)*Damp_global;
   
Location=zeros(Dof_nos,1); Location(ForceDof)=1.0;

Bcal=[zeros(Dof_nos);inv(Mass_global)]*Location;
Ccal=Acal(Dof_nos+1:2*Dof_nos,:); Dcal=Bcal(Dof_nos+1:2*Dof_nos,:);

sysc=ss(Acal,Bcal,Ccal,Dcal); sysd=c2d(sysc,Time_step);
[Acc_pure]=lsim(sysd,Forcecal,Time_series);

% Add measurement noise            % % calculate the rms of all measurements
Acc_noise=zeros(size(Acc_pure));
for i=1:Dof_nos;
   Noise_random=randn(Nt,1);
   Acc_noise(:,i)=Acc_pure(:,i)+(Noise_percen/100)*std(Acc_pure(:,i))*Noise_random/std(Noise_random);
end


clearvars Location Bcal Acc_pure Noise_percen Noise_random 


end

