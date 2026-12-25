function [pairs,names,colors] = plot_physiology_pairs()
%PLOT_PHYSIOLOGY_PAIRS Keep the same labels and colors across timing figures.
pairs = physiology_pairs();
names = ["EOG (E1 - M2)","EOG (E1 - E2)","ECG II","Mastoid (M1 - M2)"];
colors = [0.00 0.36 0.68; 0.04 0.58 0.46; 0.81 0.30 0.05; 0.69 0.09 0.44];
end
