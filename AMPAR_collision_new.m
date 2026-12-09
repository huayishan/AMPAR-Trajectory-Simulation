function [earliest_pair, earliest_point, collision_all, data, contact_pairs] = AMPAR_collision_new(data, dt)
% Equal-mass elastic hard-disc collision rule retained from the original.
% Resolve approaching contacts first; callers MUST consume corrected data.
space_tol=1e-7; time_tol=1e-12*max(1,dt);
active=find(data(:,6)>=0);
P=data(:,1:2); R=data(:,5);
V=zeros(size(P));
if dt>0, V(active,:)=(data(active,3:4)-P(active,:))/dt; end
inactive=data(:,6)==-1;
data(inactive,3:4)=P(inactive,:);
contact_pairs=zeros(0,2); collision_all=zeros(0,3);
earliest_pair=zeros(0,2); earliest_point=zeros(0,2);
if numel(active)<2 || dt<=0, return; end
[ii,jj]=find(triu(true(numel(active)),1));
ii=active(ii); jj=active(jj);
r=P(ii,:)-P(jj,:); dist=sqrt(sum(r.^2,2)); radii=R(ii)+R(jj);
if any(dist<radii-space_tol)
    error('Simulation:Overlap','Active receptors overlap before collision handling.');
end
contacts=find(dist<=radii+space_tol);
velocity_tol=1e-12*max(1,max(sqrt(sum(V.^2,2))));
% Revisit coupled contacts (e.g. three discs) until all are separating.
for sweep=1:1000
    changed=false;
    for k=contacts'
        i=ii(k); j=jj(k); n=r(k,:)/dist(k);
        vn=dot(V(i,:)-V(j,:),n);
        if vn < -velocity_tol
            V(i,:)=V(i,:)-vn*n;
            V(j,:)=V(j,:)+vn*n;
            contact_pairs(end+1,:)=[i,j]; %#ok<AGROW>
            changed=true;
        end
    end
    if ~changed, break; end
    if sweep==1000
        error('Simulation:ContactConvergence','Contact resolution did not converge.');
    end
end
contact_pairs=unique(contact_pairs,'rows','stable');
data(active,3:4)=P(active,:)+V(active,:)*dt;
dv=V(ii,:)-V(jj,:);
a=sum(dv.^2,2); b=2*sum(r.*dv,2); c=dist.^2-radii.^2;
disc=b.^2-4*a.*c;
valid=dist>radii+space_tol & a>0 & b<0 & disc>=0;
idx=find(valid);
% Stable incoming root for c>0, b<0 (avoids subtractive cancellation).
times=2*c(idx)./(-b(idx)+sqrt(disc(idx)));
keep=times>time_tol & times<=dt+time_tol;
idx=idx(keep); times=min(times(keep),dt);
idx=idx(:); times=times(:);
collision_all=[ii(idx),jj(idx),times];
collision_all=reshape(collision_all,[],3);
if ~isempty(times)
    first=abs(times-min(times))<=time_tol;
    earliest_pair=collision_all(first,1:2);
    t=times(first);
    earliest_point=(P(earliest_pair(:,1),:)+V(earliest_pair(:,1),:).*t + ...
                    P(earliest_pair(:,2),:)+V(earliest_pair(:,2),:).*t)/2;
end
end
