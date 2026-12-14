function plot_mimo_comparison(T,R,C)

M = C.mode;

G = R{1}.G;

%% Figure 1 - Point Cloud vs Ground Truth

X = G(:,1).*cosd(G(:,4)).*cosd(G(:,3));

Y = G(:,1).*cosd(G(:,4)).*sind(G(:,3));

Z = G(:,1).*sind(G(:,4));

figure('Color','w');

plot3(X,Y,Z,'kp', ...
    'MarkerSize',17, ...
    'LineStyle','none');

hold on

mk = ["o","s","+"];

for b = 1:3

    P = R{1}.cloud{b};

    plot3(P.x,P.y,P.z, ...
        'LineStyle','none', ...
        'Marker',mk(b), ...
        'MarkerSize',16-3*b);

    writetable(P, ...
        fullfile(C.root,"base_"+M(b)+".csv"));

end

grid on

axis equal

view(35,25);

xlabel('Forward (m)');

ylabel('Lateral (m)');

zlabel('Height (m)');

legend(["GT" M]);

title('5A | First frame');

saveplot(C,"01_cloud");


%% Detection and separation curves

for k = [2 5 6]

    figure('Color','w');

    hold on

    for b = 1:3

        t = T(T.Test==C.tags(k) & T.M==b,:);

        errorbar( ...
            t.X, ...
            t.Success, ...
            t.Success-t.Low, ...
            t.High-t.Success, ...
            '-o');

    end

    labels = [ ...
        "", ...
        "Reference ADC SNR (dB)", ...
        "", ...
        "", ...
        "Range gap (m)", ...
        "Speed gap (m/s)"];

    xlabel(labels(k));

    ylim([-.04 1.04]);

    grid on

    legend(M,'Location','best');

    if k==2

        ylabel('Target match probability');

    else

        ylabel('Target separation probability');

    end

    saveplot(C,C.tags(k)+"_curve");

end


%% Stage 1 vs Stage 2 RMSE

t = T(T.Test=="5A",:);

figure('Color','w');

tiledlayout(1,2);

nexttile

bar([t.R0 t.R1]);

ylabel('Range RMSE (m)');

xticklabels(M);

legend('Stage 1','Stage 2');

nexttile

bar([t.V0 t.V1]);

ylabel('Velocity RMSE (m/s)');

xticklabels(M);

legend('Stage 1','Stage 2');

saveplot(C,"03_rmse");


%% Range-velocity coupling

figure('Color','w');

tiledlayout(2,1);

for k = 1:2

    nexttile

    hold on

    for b = 1:3

        t = T(T.Test=="5G" & T.M==b,:);

        if k==1

            y = t.BiasR;

        else

            y = t.BiasV;

        end

        plot(t.X,y,'-o');

    end

    if k==1

        ylabel('Range bias (m)');

    else

        ylabel('Speed bias (m/s)');

    end

    xlabel('True velocity (m/s)');

    grid on

    legend(M);

end

saveplot(C,"06_bias");


%% Unmatched peaks

figure('Color','w');

tiledlayout(1,2);

nexttile

hold on

for b = 1:3

    t = T(T.Test=="5B" & T.M==b,:);

    plot(t.X,t.Extra,'-o');

end

xlabel('Reference ADC SNR (dB)');

ylabel('Unmatched peaks/frame');

grid on

legend(M);

nexttile

t = T(T.Test=="5D",:);

bar(reshape(t.Extra,3,[]).');

xticklabels(["On grid","Off grid"]);

ylabel('Unmatched peaks/frame');

legend(M);

saveplot(C,"07_extra");

end


%% Save graphics

function saveplot(C,name)

exportgraphics(gcf, ...
    fullfile(C.root,name+".png"), ...
    'Resolution',180);

end