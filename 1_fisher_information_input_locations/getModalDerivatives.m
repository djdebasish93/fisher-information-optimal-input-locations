% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ etaddot, etaddot_w, etaddot_z] = getModalDerivatives( omeg, zet, time_final, force_final)

    omeg_d=omeg*sqrt(1-zet^2);
    Time_Step=time_final(2)-time_final(1);

   I1_pre=exp(-zet*omeg*time_final).*sin(omeg_d*time_final);               %% expression of I1
    I1=conv(force_final,I1_pre)*Time_Step;                             %% convolution integral of I1
    I1_ul=I1(1:length(force_final));                               %% taking the first half of convolution integral of I1
    
    eta=1/omeg_d*I1_ul;
    
    I2_pre=exp(-zet*omeg*time_final).*cos(omeg_d*time_final);               %% expression of I2
    I2=conv(force_final,I2_pre)*Time_Step;                             %% convolution integral of I2
    I2_ul=I2(1:length(force_final));                                   %% taking the first half of convolution integral of I2
    
    etadot=-zet*omeg*eta+I2_ul;                                                             %% expression of eta_tilde_dot
    etaddot=force_final -2*zet*omeg*etadot-omeg^2*eta;             %% expression of eta_tilde_ddot
    
    I1w_pre=time_final.*exp(-zet*omeg*time_final).*(sqrt(1-zet^2)*cos(omeg_d*time_final)-zet*sin(omeg_d*time_final));           %% expression of del I1 by del w
      I1w=conv(force_final,I1w_pre)*Time_Step;
      I1w_ul=I1w(1:length(force_final));
      
      I2w_pre=-time_final.*exp(-zet*omeg*time_final).*(sqrt(1-zet^2)*sin(omeg_d*time_final)+zet*cos(omeg_d*time_final));            %% expression of del I2 by del w
      I2w=conv(force_final, I2w_pre)*Time_Step;
      I2w_ul=I2w(1:length(force_final));   
      
      etaddot_w= -(1-2*zet^2)/sqrt(1-zet^2)*(I1_ul+omeg* I1w_ul)-2*zet*(I2_ul+omeg* I2w_ul);            %% exp of del_eta_ddot by del omega
      
      I1z_ul=omeg/sqrt(1-zet^2)*I2w_ul;             %% expression of del I1 by del zeta
      I2z_ul=-omeg/sqrt(1-zet^2)*I1w_ul;            %% expression of del I2 by del zeta
      
       etaddot_z=omeg/sqrt(1-zet^2)*(zet*(3-2*zet^2)/(1-zet^2)*I1_ul-(1-zet^2)*I1z_ul)-2*omeg*(I2_ul+zet* I2z_ul);    


end

