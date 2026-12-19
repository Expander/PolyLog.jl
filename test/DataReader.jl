import DelimitedFiles

# read file row-wise into pairs of complex numbers into type T
function read_from(filename, T)
    data = DelimitedFiles.readdlm(filename, T)
    z1 = map(z -> Complex(z[1], z[2]), zip(data[:,1], data[:,2]))
    z2 = map(z -> Complex(z[1], z[2]), zip(data[:,3], data[:,4]))
    hcat(z1, z2)
end

# read file row-wise into tuples (n, z, Li(n,z)), where the real and
# imaginary parts of z and Li(n,z) are of type T
function read_with_order_from(filename, T)
    data = DelimitedFiles.readdlm(filename, T)
    [(Int(data[i,1]), Complex(data[i,2], data[i,3]), Complex(data[i,4], data[i,5])) for i in 1:size(data, 1)]
end
