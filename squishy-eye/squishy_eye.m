close all; clear all; clc

%%% Parameters
N          = 100;   % Number of eye nodes
R          = 1.0;   % Rest radius
rigidity   = 4.0;   % Higher = firmer eyeball (try 1.0 .. 8.0)
probeForce = 2.0;   % Fixed probe pushing strength (independent of rigidity)
gamma      = 0.8;   % Per-frame velocity damping (< 1.0 to settle)
baseReach  = 0.1;   % Retracted probe length
extraReach = 0.2;   % Additional extension when clicking
PmaxRatio  = 1.2;   % Safety limit for P/P0 (stops poking if exceeded)

% Sclera color endpoints (rest white -> max-pressure red)
colorWhite = [0.97 0.95 0.92];
colorRed   = [0.92 0.25 0.22];

% Derived equilibrium constants (N-independent macroscopic stiffness)
kN        = rigidity * (N / 36)^2;
P0        = 2 * kN * tan(pi / N);
A0        = 0.5 * N * R^2 * sin(2 * pi / N);
substeps  = max(6, ceil(sqrt(5 * kN / 0.30)));
dt        = 1 / substeps;
damp      = gamma^dt;

%%% Initial State
theta = linspace(0, 2*pi, N + 1)';
theta(end) = [];
x  = R * cos(theta);
y  = R * sin(theta);
vx = zeros(N, 1);
vy = zeros(N, 1);

irisPos  = [0, 0];
pupilR   = 0.18 * R;
probeExt = 0;

%%% Figure & Graphics Setup
fig = figure('Name', 'Squishy Eye (Tonometer)', ...
    'Color', [0.14 0.12 0.13], ...
    'NumberTitle', 'off', ...
    'Pointer', 'crosshair');
ax = axes('Parent', fig, 'Color', [0.14 0.12 0.13], ...
    'XColor', 'none', 'YColor', 'none');
axis(ax, 'equal');
xlim(ax, [-2.2 2.2]);
ylim(ax, [-1.8 1.8]);
hold(ax, 'on');

% Sclera (straight polygon between nodes)
hSclera = patch(ax, x, y, colorWhite, ...
    'EdgeColor', [0.71 0.47 0.45], 'LineWidth', 3);

% Iris, pupil, and specular highlight
angC  = linspace(0, 2*pi, 40);
irisR = 0.40 * R;
hIris  = patch(ax, irisR*cos(angC), irisR*sin(angC), [0.30 0.49 0.43], ...
    'EdgeColor', [0.18 0.31 0.27], 'LineWidth', 2);
hPupil = patch(ax, pupilR*cos(angC), pupilR*sin(angC), [0.07 0.07 0.07], ...
    'EdgeColor', 'none');
hSpec  = patch(ax, 0.08*cos(angC) - 0.12, 0.08*sin(angC) + 0.12, [1 1 1], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.85);

% Optional node markers (set 'Visible','off' to hide)
hNodes = plot(ax, x, y, 'o', 'MarkerSize', 3.5, ...
    'MarkerFaceColor', [0.42 0.64 0.58], 'MarkerEdgeColor', [0.1 0.1 0.1]);

% Tonometer white arrow probe (shaft + arrowhead)
hShaft = plot(ax, [0 0], [0 0], '-', 'Color', [1 1 1], 'LineWidth', 2.5);
hHead  = patch(ax, [0 0 0], [0 0 0], [1 1 1], 'EdgeColor', [0.1 0.1 0.1]);

% Shared mouse state & callbacks
fig.UserData = struct('ax', ax, 'pos', [1.8, 0], 'down', false, 'angle', pi);
set(fig, 'WindowButtonMotionFcn', @onMove);
set(fig, 'WindowButtonDownFcn',   @onDown);
set(fig, 'WindowButtonUpFcn',     @onUp);

%%% Main Simulation Loop
while ishandle(fig)
    ud = fig.UserData;
    mx = ud.pos(1);  my = ud.pos(2);
    distToEye = hypot(mx, my);
    if distToEye > 1e-3
        ud.angle = atan2(-my, -mx);
        fig.UserData = ud;
    end
    ox = -cos(ud.angle);
    oy = -sin(ud.angle);

    % Smooth probe extension on click
    probeExt = probeExt + (double(ud.down) - probeExt) * 0.28;
    shaftLen = baseReach + probeExt * extraReach;

    % Ray-polygon intersection to detect exact single-point contact
    [boundaryR, hitIdx, hitU] = boundaryRadiusAlongRay(x, y, ox, oy, R);
    rawTipDist  = distToEye - shaftLen;
    penetration = max(0, boundaryR - rawTipDist);
    isPoking    = ud.down && (penetration > 0) && (hitIdx > 0);

    pressureRatio = 1.0;

    % --- Physics substeps ---
    for s = 1:substeps
        xNext = circshift(x, -1);  xPrev = circshift(x, 1);
        yNext = circshift(y, -1);  yPrev = circshift(y, 1);

        % 1. Internal pressure from exact shoelace area (strong incompressibility)
        area          = 0.5 * sum(x .* yNext - xNext .* y);
        pressureRatio = (A0 / max(area, 0.15 * A0))^4;
        P             = P0 * pressureRatio;
        fx            =  0.5 * P * (yNext - yPrev);
        fy            = -0.5 * P * (xNext - xPrev);

        % 2. Neighboring springs (surface tension)
        fx = fx + kN * (xNext + xPrev - 2 * x);
        fy = fy + kN * (yNext + yPrev - 2 * y);

        % Stop mouse poke if internal pressure exceeds safety limit
        if pressureRatio >= PmaxRatio && isPoking
            isPoking     = false;
            ud.down      = false;
            fig.UserData = ud;
        end

        % 3. Single-point tonometer contact (fixed probe strength, independent of rigidity)
        if isPoking
            Ftip = probeForce * (N / 36) * penetration;
            jHit = mod(hitIdx, N) + 1;
            fx(hitIdx) = fx(hitIdx) - ox * (1 - hitU) * Ftip;
            fy(hitIdx) = fy(hitIdx) - oy * (1 - hitU) * Ftip;
            fx(jHit)   = fx(jHit)   - ox * hitU * Ftip;
            fy(jHit)   = fy(jHit)   - oy * hitU * Ftip;
        end

        % Semi-implicit Euler step + damping
        vx = (vx + fx * dt) * damp;
        vy = (vy + fy * dt) * damp;
        x  = x + vx * dt;
        y  = y + vy * dt;

        % Keep eye center anchored at (0, 0)
        x  = x  - mean(x);   y  = y  - mean(y);
        vx = vx - mean(vx);  vy = vy - mean(vy);
    end

    % --- Map internal pressure to sclera redness ---
    redFrac     = min(max((pressureRatio - 1.0) / (PmaxRatio - 1.0), 0), 1);
    scleraColor = (1 - redFrac) * colorWhite + redFrac * colorRed;

    % --- Update iris & pupil ---
    look = min(distToEye * 0.22, 0.36 * R);
    targetIris = [ox, oy] * look;
    irisPos = irisPos + (targetIris - irisPos) * 0.16;
    targetPupil = (0.18 + 0.07 * isPoking) * R;
    pupilR = pupilR + (targetPupil - pupilR) * 0.15;

    % --- Clamp probe tip strictly outside deformed boundary ---
    updatedR   = boundaryRadiusAlongRay(x, y, ox, oy, R);
    clampedTip = max(rawTipDist, updatedR + 0.015);
    tipPt  = [ox, oy] * clampedTip;
    basePt = [ox, oy] * (clampedTip + shaftLen);

    % --- Render ---
    set(hSclera, 'XData', x, 'YData', y, 'FaceColor', scleraColor);
    set(hNodes,  'XData', x, 'YData', y);
    set(hIris,   'XData', irisPos(1) + irisR*cos(angC), ...
        'YData', irisPos(2) + irisR*sin(angC));
    set(hPupil,  'XData', irisPos(1) + pupilR*cos(angC), ...
        'YData', irisPos(2) + pupilR*sin(angC));
    set(hSpec,   'XData', irisPos(1) - 0.12 + 0.08*cos(angC), ...
        'YData', irisPos(2) + 0.12 + 0.08*sin(angC));

    % Update arrow shaft & triangular head
    set(hShaft, 'XData', [basePt(1), tipPt(1) + ox*0.03], ...
        'YData', [basePt(2), tipPt(2) + oy*0.03]);
    px = -oy; py = ox;
    headX = [tipPt(1), tipPt(1) + ox*0.06 + px*0.03, tipPt(1) + ox*0.06 - px*0.03];
    headY = [tipPt(2), tipPt(2) + oy*0.06 + py*0.03, tipPt(2) + oy*0.06 - py*0.03];
    set(hHead, 'XData', headX, 'YData', headY);

    drawnow limitrate;
    pause(0.016);
end

%% Callbacks
function onMove(src, ~)
    cp = get(src.UserData.ax, 'CurrentPoint');
    src.UserData.pos = cp(1, 1:2);
end
function onDown(src, ~)
    onMove(src, []);
    src.UserData.down = true;
end
function onUp(src, ~)
    src.UserData.down = false;
end

function [maxT, hitIdx, hitU] = boundaryRadiusAlongRay(x, y, ox, oy, fallbackR)
% Ray from (0,0) along unit vector (ox, oy) intersected with polygon edges.
    n = numel(x);
    maxT   = fallbackR;
    hitIdx = 0;
    hitU   = 0;
    found  = false;
    for i = 1:n
        j = mod(i, n) + 1;
        sx = x(j) - x(i);  sy = y(j) - y(i);
        denom = ox * sy - oy * sx;
        if abs(denom) < 1e-8, continue; end
        t = (x(i) * sy - y(i) * sx) / denom;
        u = (x(i) * oy - y(i) * ox) / denom;
        if t > 0 && u >= -1e-4 && u <= 1 + 1e-4
            if ~found || t > maxT
                maxT   = t;
                hitIdx = i;
                hitU   = min(max(u, 0), 1);
                found  = true;
            end
        end
    end
end