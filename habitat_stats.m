% ---------------First Order Statistics ----------------
% Average Timeseries for Each Tumor Segment 
Seg1_avg = mean(Seg1_time);
Seg2_avg = mean(Seg2_time);
Seg4_avg = mean(Seg4_time);

% Plot Spatial Standard Deviation of Bold Signal Within Mask over Time 
S1_std_s = std(Seg1_time);
S2_std_s = std(Seg2_time);
S4_std_s = std(Seg4_time);

plot(S1_std_s)
hold on 
plot(S2_std_s)
plot(S4_std_s)
title('Time Series: Bold SD Across Tumor Segment over Time')
xlabel('Bold Frame')
ylabel('SD')
legend('S1','S2','S4') 
hold off 

% Temporal Standard Deviation of Bold Signal over Space 
S1_std_t = std(Seg1_time,0,2);
S2_std_t = std(Seg2_time,0,2);
S4_std_t = std(Seg4_time,0,2);

plot(S1_std_t)
hold on 
title('Time Series: Temporal SD Across Tumor Segment over Space')
xlabel('Voxel')
ylabel('Bold SD')
legend('Segment 1')
hold off 

plot(S2_std_t)
hold on 
title('Time Series: Temporal SD Across Tumor Segment over Space')
xlabel('Voxel')
ylabel('Bold SD')
legend('Segment 2') 
hold off 

plot(S4_std_t)
hold on 
title('Time Series: Temporal SD Across Tumor Segment over Space')
xlabel('Voxel')
ylabel('Bold SD')
legend('Segment 4') 
hold off 

% Plot Bold segment changes over time 
plot(Seg1_avg)
hold on 
plot(Seg2_avg)
plot(Seg4_avg)
title('Time Series: Mean Bold Signal of Tumor Segments over Time')
xlabel('Bold Frame')
ylabel('Bold Amplitude (AU)')
legend('S1','S2','S4') 
hold off 