% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [DebaReqd,Omega_Hz,Damping_ratio] = AllFuncShear6(Dof_Nos,...
    Mass,Stiff,Damping_ratio,ForceDof,ExtraNoise,Reqd_Modes,Time_step,Duration,Force_amp)

[Mass_global,Stiff_global,Damp_global,Omega_Hz,Exactphi] = MatrixCal(Dof_Nos,Mass,Stiff,Damping_ratio);

[Acc_noise] = ResponseCal(Dof_Nos,ForceDof,ExtraNoise,...
    Mass_global,Stiff_global,Damp_global,Time_step,Duration,Force_amp);

cut=2*Dof_Nos;
[Final_Freq,Final_Zeta,Final_ModeShapes] = EraOutput(Acc_noise',cut,Time_step);
 

%% Complex Ultra Version

MAC  = Mac2D( Exactphi, Final_ModeShapes );
[~,ModeId]=max(MAC);  
ComboMat=[ModeId; Final_Freq'; Final_Zeta'; Final_ModeShapes];

NosIdModes=numel(Reqd_Modes);
NewMat=zeros(size(ComboMat,1), NosIdModes);

for i=1:NosIdModes;   %% working with first 4 modes only.. which is enough for me
    findMode=find(ModeId==i);
    Present=isempty(findMode);
    if Present==1;
        NewMat(:,i)=zeros(Dof_Nos+3,1);     % Dof_Nos for phi, 3 for freq, zeta and mode id
    else
        NewMat(:,i)=ComboMat(:,findMode(1));
    end
end


SmallMat=zeros(7,NosIdModes);

for i=1:NosIdModes
    if NewMat(1,i)==0;
        SmallMat(1,i)=0;            %% mac value
               
        SmallMat(2,i)=-(NewMat(2,i)-Omega_Hz(i));                    %% absolute error
        SmallMat(3,i)=-(NewMat(3,i)-Damping_ratio*100);              %% absolute error
        SmallMat(4,i)=(1-SmallMat(1,i));                             %% absolute error
        
        SmallMat(5,i)=-(NewMat(2,i)-Omega_Hz(i))/Omega_Hz(i)*100;                        %% relative error
        SmallMat(6,i)=-(NewMat(3,i)-Damping_ratio*100)/(Damping_ratio*100)*100;          %% relative error
        SmallMat(7,i)=(1-SmallMat(1,i))*100;                                             %% relative error
    else
        SmallMat(1,i)=Mac2D(NewMat(4:end,i), Exactphi(:,i));            %% mac value
                
        SmallMat(2,i)=-(NewMat(2,i)-Omega_Hz(i));                    %% absolute error
        SmallMat(3,i)=-(NewMat(3,i)-Damping_ratio*100);              %% absolute error
        SmallMat(4,i)=(1-SmallMat(1,i));                             %% absolute error
        
        SmallMat(5,i)=-(NewMat(2,i)-Omega_Hz(i))/Omega_Hz(i)*100;                        %% relative error
        SmallMat(6,i)=-(NewMat(3,i)-Damping_ratio*100)/(Damping_ratio*100)*100;          %% relative error
        SmallMat(7,i)=(1-SmallMat(1,i))*100;                                             %% relative error
    end
end

DebaReqd=[NewMat(1:3,:); SmallMat; NewMat(4:end,:)];

end

