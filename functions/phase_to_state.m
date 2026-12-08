function y = phase_to_state(theta,maps)
t = double(maps.tRef(:));
Y = double(maps.yRef);
y = interp1([t; 2*pi],[Y; Y(1,:)],mod(double(theta(:)),2*pi),'linear');
end
