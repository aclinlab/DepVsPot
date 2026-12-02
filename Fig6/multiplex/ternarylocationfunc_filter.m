function z=ternarylocationfunc_filter(a,halfwidth)

% same as binarylocationfunc, but includes the idea of a central mixing area
% with turbulent flow of both odors. 
% the chamber is 50mm long and the exit vents are 5mm long, so in terms of
% the -1 -> +1 coordinates, the vent area is between -0.1 and +0.1.
% However the fly is about 2.5mm long and in video processing we are measuring the location of
% its opaque centroid - so i have added another 1.25mm (or 0.05 coordinate
% units) to the vent area to allow for the fly's length

% old version that used if loop to replace numbers in the POSITION vectors
% if a > 0.15
% 	z = 1;
% elseif a < -0.15
% 	z = -1;
% else
% 	z = 0;
% end

% new version that uses find coordinates instead
z=zeros(size(a));

% middle = find(-0.15 >= a >= 0.15);
% z(middle) = 0;

%Define the half-width of the choicepoint
cp=halfwidth;

right = find(a > cp);
z(right) = 1;

left = find(a < -cp);
z(left) = -1;



