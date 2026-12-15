% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ Mass_global, Stiff_global, Damp_global, Exactphi, Omega_Hz, Normalized_Phi] = M_ShearAssembly(Nos_dof, Mass, Stiffness, Damping_ratio)

Mass_global=diag(Mass);

Stiff_global=zeros(Nos_dof);
Stiff_global(Nos_dof,Nos_dof)=Stiffness(Nos_dof);
Stiff_global(Nos_dof,Nos_dof-1)=-Stiffness(Nos_dof);
Stiff_global(1,1)=Stiffness(1)+Stiffness(2);
Stiff_global(1,2)=-Stiffness(2);
for i=2:Nos_dof-1
    Stiff_global(i,i)=Stiffness(i)+Stiffness(i+1);
    Stiff_global(i,i+1)=-Stiffness(i+1);
    Stiff_global(i,i-1)=-Stiffness(i);
end

[Exactphi,Lambda]=eig(Stiff_global,Mass_global);
lambda=diag(Lambda);
freq=sqrt(lambda)/2/pi;

[freq,indx]=sort(freq,'ascend');
Exactphi1=zeros(size(Exactphi));

for i=1:length(freq); 
    Exactphi1(:,i)=Exactphi(:,indx(i)); 
end
Exactphi=Exactphi1;

WhichModes=1:Nos_dof;
[ Normalized_Phi ] = O_UnitNormMS( WhichModes, Exactphi);

Omega_rad=sort(sqrt(eig(Stiff_global,Mass_global)));        %rayleigh damping
Omega_Hz=Omega_rad/2/pi;

% rayleigh damping
Alpha_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2))*Omega_rad(1)*Omega_rad(2);
Beta_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2));
Damp_global=Alpha_cal*Mass_global+Beta_cal*Stiff_global;  


end

