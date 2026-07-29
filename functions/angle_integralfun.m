function angle = angle_integralfun(data, opts)
    angle = trapz(opts.D, data.mie);
end