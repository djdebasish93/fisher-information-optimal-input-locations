% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ MAC ] = Mac2D( AnalyticalPhi, ExperimentalPhi )

  for i=1:size(AnalyticalPhi,2)
      for j=1:size(ExperimentalPhi,2)
            MAC(i,j)= (abs(AnalyticalPhi(:,i)'*ExperimentalPhi(:,j)))^2/...
                ((AnalyticalPhi(:,i)'*AnalyticalPhi(:,i))*(ExperimentalPhi(:,j)'*ExperimentalPhi(:,j)));
      end
  end


end

