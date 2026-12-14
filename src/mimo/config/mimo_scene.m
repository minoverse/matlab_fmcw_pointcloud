function scene = mimo_scene(name)

%% Target parameters
% [Range, Velocity, Azimuth, Elevation, Amplitude]

switch name

    case 'legacy_two_targets'

        targets = [
            30,  10,  15, 10, 1.0;
            55,  -5, -20, -8, 0.7
            ];

    case 'static_boresight'

        targets = [
            30, 0, 0, 0, 1.0
            ];

    case 'static_off_axis'

        targets = [
            30, 0, 15, -8, 1.0
            ];

    case 'moving_target'

        targets = [
            30, 3, 15, -8, 1.0
            ];

    case 'comparison_two_targets'

        targets = [
            30,  3,  15, 10, 1.0;
            45, -2, -20, -8, 0.7
            ];

    otherwise

        error("Unknown target scene.");

end


%% Scene structure

scene.range_m = targets(:, 1);

scene.velocity_mps = targets(:, 2);

scene.az_deg = targets(:, 3);

scene.el_deg = targets(:, 4);

scene.amplitude = targets(:, 5);

end