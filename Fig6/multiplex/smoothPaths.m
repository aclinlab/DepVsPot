function cX = smoothPaths(cX)
%Applies a Savitzky-Golay smoothing filter to the tracking data to reduce
%tracking artifacts


%Sets the size of the smoothing window
spanPC=0.005;
order=2;

%the span most be odd, so one is automatically subtracted from it if
%spanPC percent of the length is an even number
span1=floor(size(cX,1)*spanPC);
span2=span1-(1-mod(span1,2));
    
for i=1:size(cX,2)
    
    %original proprietary version:
    %fb.data.cX(:,i)=smooth(fb.data.cX(:,i),spanPC,'sgolay',order);
    % Alistair Muldal replaced this with an open-source version of the
    % Savitzy-Golay filter on 30/03/11for users who don't
    % have the curve-fitting toolbox 
    
    
    cX(:,i)=savitzkyGolayFilt(cX(:,i),order,0,span2);
end