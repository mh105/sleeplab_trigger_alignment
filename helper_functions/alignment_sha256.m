function hex = alignment_sha256(bytes)
% SHA-256 of the exact CSV or MAT file bytes, independent of text encoding.
digest = java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(bytes(:),'int8'));
hex = lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
