% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ Acc_pure ] = Z_AmbientVibration( Dof_nos, Force_amp, Mass_global, Stiff_global, Damp_global, Time_step,Duration )

Time_series=(Time_step:Time_step:Duration)';        %time series
Nt=length(Time_series);



%% Additional WGN
Force_WGN=zeros(Nt,Dof_nos);
for i=1:Dof_nos
    Force_WGN(:,i)=Force_amp(i)*randn(Nt,1);
end

force(1,:)=0;
force(2:Nt+1,1)=Time_series;
force(2:Nt+1,2:Dof_nos+1)=Force_WGN;

Timecal=force(:,1);
Forcecal=force(:,2:end);

% State transition matrix
Acal=zeros(2*Dof_nos);
Acal(1:Dof_nos,Dof_nos+1:2*Dof_nos)=eye(Dof_nos);
Acal(Dof_nos+1:2*Dof_nos,1:Dof_nos)=-inv(Mass_global)*Stiff_global;
Acal(Dof_nos+1:2*Dof_nos,Dof_nos+1:2*Dof_nos)=-inv(Mass_global)*Damp_global;

   
% Excitation localization matrix 
Location=eye(Dof_nos); 
% Bcal=zeros(2*Dof_nos,1);
% Bcal(Dof_nos+1:2*Dof_nos)=inv(Mass_global)*Location;

Bcal=[zeros(Dof_nos); inv(Mass_global)*Location];


% initial condition
Initial_con=zeros(2*Dof_nos,1);   % initial conditions
 [Ycal,~]=lsim(Acal,Bcal,Acal,Bcal,Forcecal,Timecal,Initial_con);
 
 % Acceleration response
Acc_pure=Ycal(:,Dof_nos+1:2*Dof_nos);

end

