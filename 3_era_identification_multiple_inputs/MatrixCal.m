% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ Mass_Mat, Stiff_Mat, Damp_Mat, Omega_Hz, Exactphi ] = MatrixCal( Dof_Nos, Mass, Stiff, Damping_ratio )

% Dof_Nos=3;           %no of dof

% Mass=2500*ones(1,Dof_Nos); 

Mass_Mat=diag(Mass);

% Stiff=10^6*5*ones(1,Dof_Nos);

Stiff_Mat=zeros(Dof_Nos);
Stiff_Mat(Dof_Nos,Dof_Nos)=Stiff(Dof_Nos);
Stiff_Mat(Dof_Nos,Dof_Nos-1)=-Stiff(Dof_Nos);
Stiff_Mat(1,1)=Stiff(1)+Stiff(2);
Stiff_Mat(1,2)=-Stiff(2);
for i=2:Dof_Nos-1
    Stiff_Mat(i,i)=Stiff(i)+Stiff(i+1);
    Stiff_Mat(i,i+1)=-Stiff(i+1);
    Stiff_Mat(i,i-1)=-Stiff(i);
end

[Exactphi,Lambda]=eig(Stiff_Mat,Mass_Mat);
lambda=diag(Lambda);
freq=sqrt(lambda)/2/pi;

[freq,indx]=sort(freq,'ascend');
Exactphi1=zeros(size(Exactphi));

for i=1:length(freq); 
    Exactphi1(:,i)=Exactphi(:,indx(i)); 
end
Exactphi=Exactphi1;

Omega_rad=sort(sqrt(eig(Stiff_Mat,Mass_Mat)));        %rayleigh damping
Omega_Hz=Omega_rad/2/pi;


% rayleigh damping
% Damping_ratio=0.03;      %damping ratios
Alpha_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2))*Omega_rad(1)*Omega_rad(2);
Beta_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2));
Damp_Mat=Alpha_cal*Mass_Mat+Beta_cal*Stiff_Mat;  




end

