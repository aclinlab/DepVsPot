function cX = removeTrackingArtifacts(cX, trackingArtifactJumpThreshold)
% if the fly's position suddenly jumps from one frame to the next to
% exactly 0, it's likely a failure of tracking
% This function goes through each time frame of each position trace in the
% input cX and a frame has position zero and the jump from the previous
% frame exceeds the input threshold (trackingArtifactJumpThreshold), it
% will scan ahead and convert all 0s to the previous position
% inputs:
% cX: the cX field of fb.data.cX
% trackingArtifactJumpThreshold: threshold for determining a jump. 0.2
% seems to work fine.
% example function call:
% fb.data.cX = removeTrackingArtifacts(fb.data.cX, 0.2);

for i=1:size(cX,2)
    % set initial time frame
    t = 2;
    while t<=size(cX,1)
        % if this frame's position is 0 and it's further away from the
        % previous position by more than the tracking artifact jump
        % threshold
        if (cX(t,i)==0)&&(abs(cX(t-1,i))>trackingArtifactJumpThreshold)
            u = t;
            previousPosition = cX(t-1,i);
            % convert all the 0s into the previous position (assume the fly
            % did not move during that time)
            while (u<=size(cX,1)) && (cX(u,i)==0)
                cX(u,i) = previousPosition;
                u=u+1;
            end
            % update t
            t = u;
        end
        t = t+1;
    end
end

end