# Small JSON writer for the cluster jobs. The cluster has no JSON package.

# Return the JSON text of a value: Dict, Vector, String, Number, Bool or nothing.
function jsonval(x)
    if x === nothing
        return "null"
    elseif x isa Bool
        return x ? "true" : "false"
    elseif x isa AbstractString
        s = replace(String(x), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "", "\t" => " ")
        return "\"" * s * "\""
    elseif x isa Integer
        return string(x)
    elseif x isa AbstractFloat
        return isfinite(x) ? string(Float64(x)) : "null"
    elseif x isa AbstractDict
        return "{" * join(["\"$(k)\": $(jsonval(x[k]))" for k in sort(collect(keys(x)); by = string)], ", ") * "}"
    elseif x isa AbstractVector || x isa Tuple
        return "[" * join([jsonval(v) for v in x], ", ") * "]"
    else
        return jsonval(string(x))
    end
end
