% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [DebaReqd1,DebaReqd2] = AllERAFuncShearMultiAct2(Dof_Nos,Mass,Stiff,...
    Damping_ratio,Act_Loc,ExtraNoise,Reqd_Modes,input_force,Nt,...
    Time_series,nmark)

Time_step=Time_series(2)-Time_series(1);

[Mass_global,Stiff_global,Damp_global,Omega_Hz,Exactphi ] = MatrixCal(Dof_Nos,Mass,Stiff,Damping_ratio );

[Acc_noise,RealForce] = ResponseCalWGNmultiAct_New(Dof_Nos,Act_Loc,...
    ExtraNoise,Mass_global,Stiff_global,Damp_global,input_force,Nt,Time_series);
 
[freq_est, damp_est, MS_est] = IdentifyMarkov(RealForce,Acc_noise,Time_step,nmark);

%% Compare identified and true real modal parameters
id_modes=Reqd_Modes; nmodes=numel(id_modes);
freq_err=zeros(1,nmodes); damp_err=zeros(1,nmodes); EMAC=zeros(1,nmodes);
freq_err2=zeros(1,nmodes); damp_err2=zeros(1,nmodes); EMAC2=zeros(1,nmodes);

freq=Omega_Hz(1:nmodes);
damp=Damping_ratio*ones(1,nmodes);
MS=Exactphi(:, 1:nmodes);



for j=1:nmodes;

    freq_err(j)=(freq_est(j)-freq(j));
    damp_err(j)=(damp_est(j)-damp(j));
    freq_err2(j)=(freq_est(j)-freq(j))/freq(j)*100;
    damp_err2(j)=(damp_est(j)-damp(j))/damp(j)*100;
    
    num=MS_est(:,j)'*MS(:,id_modes(j)); num=num^2;
    den1=MS_est(:,j)'*MS_est(:,j);den2=MS(:,id_modes(j))'*MS(:,id_modes(j));den=den1*den2;
    MAC=num/den;
    EMAC(j)=1-MAC;
    EMAC2(j)=(1-MAC)*100;
    

end

DebaReqd1=[freq_err; damp_err; EMAC];
DebaReqd2=[freq_err2; damp_err2; EMAC2];



end

