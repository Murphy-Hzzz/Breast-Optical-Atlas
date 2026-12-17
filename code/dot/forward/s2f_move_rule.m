function [pos, info] = s2f_move_rule(mesh, x, mode, scatt_dist)
% S2F_MOVE_RULE  Own implementation of NIRFAST-9.1 move_source.m (3-D, tetrahedral branch) for one point x (1 x 3).
%   mode 'nirfast' : the NIRFAST rule step by step (used to VERIFY the rule against load_mesh):
%       r0 = closest boundary node (NIRFAST distance(); first of ties); fi = boundary faces containing r0 (faces from the
%       element list, sorted rows, unique, all 3 nodes boundary); per face pointTriangleDistance -> (dist, point);
%       smallest = faces with dist == min(dist); take the FIRST of them; n = cross(b-a, c-a)/|.| (a, b, c = its sorted nodes);
%       pos1 = point - n*d, pos2 = point + n*d (d = scatt_dist = 1/mean(mus)); first of pos1, pos2 that mytsearchn finds
%       inside the mesh; if neither -> the point is NOT moved (NIRFAST only raises an errordlg, invisible in -batch).
%   mode 'r1' (rescue R1): the SAME rule (same r0, same candidate faces, same distance d, same normal
%       construction, same pos1-then-pos2 order), except that the tie among the faces at minimal distance is not broken by
%       "take the first": every face of the tie is tried in NIRFAST's order and the first candidate point that lies inside
%       the mesh is used. A point on a boundary node has distance 0 to every face containing it, so for optodes placed on
%       nodes (all optodes of this pipeline) the whole face fan of r0 is the tie.
% Output: pos (moved position, or x itself when no candidate is inside), info (r0, n_faces, n_tied, face_used, normal,
%         candidate points, inside flags, moved).
if nargin < 4 || isempty(scatt_dist), scatt_dist = 1 / mean(mesh.mus); end
% the rule acts on the coordinates as NIRFAST reads them: stage2_write_nirfast writes %.15g, and for a point on a node every face
% of the fan is at distance ~1e-14, so the face NIRFAST picks depends on these last digits (checked on DUKE_353: without this
% rounding the replica chose a different face for 12 of 61 sources)
x = sscanf(sprintf('%.15g ', x), '%f')';
persistent faces_cache key
k = [size(mesh.nodes, 1) size(mesh.elements, 1) sum(mesh.elements(1:min(50, end), 1))];
if isempty(key) || ~isequal(key, k)
    faces = [mesh.elements(:,[1,2,3]); mesh.elements(:,[1,2,4]); mesh.elements(:,[1,3,4]); mesh.elements(:,[2,3,4])];
    faces = sort(faces, 2); faces = unique(faces, 'rows'); faces = faces(sum(mesh.bndvtx(faces), 2) == 3, :);
    faces_cache = faces; key = k;
end
faces = faces_cache;
dist = distance(mesh.nodes, mesh.bndvtx, x);
r0 = find(dist == min(dist)); r0 = r0(1);
fi = faces(sum(faces == r0, 2) > 0, :);
dd = zeros(size(fi, 1), 1); pt = zeros(size(fi, 1), 3);
for j = 1:size(fi, 1)
    [dd(j), pt(j, :)] = pointTriangleDistance([mesh.nodes(fi(j,1),:); mesh.nodes(fi(j,2),:); mesh.nodes(fi(j,3),:)], x);
end
smallest = find(dd == min(dd));
if strcmp(mode, 'nirfast'), order = smallest(1); else, order = smallest(:)'; end
info = struct('r0', r0, 'n_faces', size(fi, 1), 'n_tied', numel(smallest), 'face_used', NaN, 'normal', [NaN NaN NaN], 'pos1', [], 'pos2', [], 'inside1', [], 'inside2', [], 'moved', false, 'scatt_dist', scatt_dist);
pos = x;
for j = order
    a = mesh.nodes(fi(j,1),:); b = mesh.nodes(fi(j,2),:); c = mesh.nodes(fi(j,3),:);
    n = cross(b - a, c - a); n = n / norm(n);
    pos2 = pt(j,:) + n * scatt_dist; pos1 = pt(j,:) - n * scatt_dist;
    ind = mytsearchn(mesh, [pos1; pos2]);
    info.pos1(end+1, :) = pos1; info.pos2(end+1, :) = pos2; info.inside1(end+1) = ~isnan(ind(1)); info.inside2(end+1) = ~isnan(ind(2));
    if ~isnan(ind(1)), pos = pos1; info.face_used = j; info.normal = n; info.moved = true; break
    elseif ~isnan(ind(2)), pos = pos2; info.face_used = j; info.normal = n; info.moved = true; break
    end
end
end
