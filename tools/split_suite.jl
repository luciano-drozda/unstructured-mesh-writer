# split_suite.jl: split test_writer.jl into parts that run alone and in parallel.
#
# Usage: julia tools/split_suite.jl [OUTDIR] [--include-writer]
#
# The tool reads test_writer.jl and writes OUTDIR/part_NN.jl (default OUTDIR: parts)
# and OUTDIR/parts.txt. Each part holds the same set-up as the test file, the
# function definitions and the constant data of the file, and the tests of one
# group of sections. Every test of the file is in exactly one part. Each part
# prints one line "PART passed: N failed: M" at the end.
#
# With --include-writer a part loads src/Writer.jl with include. It reads the
# folder of the package from the variable WRITER_REPO. Use this on a machine
# where the package Writer is not installed (the file Manifest.toml needs the
# network for STADE).
#
# The groups come from a static analysis: a section that uses a global name that
# another section defines is in the same group. Names that only hold data (a
# literal, a path) are in every part. Run tools/run_parts.sh to run the parts.

# Sections that must run in one part, because one reads the files of the other.
# "Generator" reads the generated programs that "End-to-end tests" wrote in the shared folder.
const FORCED = [["End-to-end tests", "Generator"]]

# Sections that are split item by item. The names that an item defines and uses still join items.
const SPLIT_SECTIONS = ["Hierarchy", "Bodies on a wall (3-D)"]

# Sections that are one block "let ... end" without bindings. The statements of the block are
# items. A part holds the block again, with the statements of the part and the data statements.
const UNWRAP_SECTIONS = ["Bodies on a wall (3-D)"]

# A part with an item that holds this text is made K times. Part i of K sets
# WRITER_REF_SLICE to "i/K" (see the regression in test_writer.jl).
const SLICE_MARK = "WRITER_REF_SLICE"
const SLICE_COUNT = 6

function flatten!(out, a, last)
    for x in a.args
        if x isa LineNumberNode
            last[] = x.line
        elseif x isa Expr && x.head == :block
            flatten!(out, x, last)
        else
            push!(out, (last[], x))
        end
    end
    return nothing
end

function top_items(ex)
    out = Tuple{Int,Any}[]
    last = Ref(0)
    for a in ex.args
        if a isa LineNumberNode
            last[] = a.line
        elseif a isa Expr && a.head == :block
            flatten!(out, a, last)
        else
            push!(out, (last[], a))
        end
    end
    return out
end

function collect_syms!(s, a)
    if a isa Symbol
        push!(s, a)
    elseif a isa Expr
        for x in a.args
            collect_syms!(s, x)
        end
    end
    return nothing
end

# The global names that a top-level item defines.
function global_defs!(d, a)
    a isa Expr || return nothing
    if a.head == :function
        sig = a.args[1]
        while sig isa Expr && sig.head in (:call, :where, :(::))
            sig = sig.args[1]
        end
        sig isa Symbol && push!(d, sig)
    elseif a.head == :(=)
        lhs = a.args[1]
        if lhs isa Symbol
            push!(d, lhs)
        elseif lhs isa Expr && lhs.head == :tuple
            for x in lhs.args
                x isa Symbol && push!(d, x)
            end
        elseif lhs isa Expr && lhs.head == :call && lhs.args[1] isa Symbol
            push!(d, lhs.args[1])
        end
        global_defs!(d, a.args[2])
    elseif a.head == :const
        global_defs!(d, a.args[1])
    elseif a.head in (:if, :block, :toplevel, :elseif, :try)
        for x in a.args
            global_defs!(d, x)
        end
    end
    return nothing
end

function tuple_syms!(L, t)
    for x in t.args
        x isa Symbol && push!(L, x)
        x isa Expr && x.head == :tuple && tuple_syms!(L, x)
    end
    return nothing
end

# The names that an item assigns inside a scope (let, function, do, for): local names.
function local_names!(L, a, inscope)
    a isa Expr || return nothing
    a.head in (:let, :function, :do, :for, :while, :->, :generator, :filter) && (inscope = true)
    # The parameters of a function are local names.
    sig = a.head == :function ? a.args[1] : (a.head == :(=) && a.args[1] isa Expr && a.args[1].head == :call ? a.args[1] : nothing)
    while sig isa Expr && sig.head in (:where, :(::))
        sig = sig.args[1]
    end
    if sig isa Expr && sig.head == :call
        for x in sig.args[2:end]
            while x isa Expr && x.head in (:(::), :kw, :parameters)
                x = x.args[1]
            end
            x isa Symbol && push!(L, x)
        end
    end
    if a.head == :do
        p = a.args[2]
        p isa Expr && p.head == :(->) && (p = p.args[1])
        p isa Symbol && push!(L, p)
        p isa Expr && p.head == :tuple && foreach(x -> x isa Symbol && push!(L, x), p.args)
    end
    if inscope && a.head == :(=)
        lhs = a.args[1]
        if lhs isa Symbol
            push!(L, lhs)
        elseif lhs isa Expr && lhs.head == :tuple
            tuple_syms!(L, lhs)
        elseif lhs isa Expr && lhs.head == :(::) && lhs.args[1] isa Symbol
            push!(L, lhs.args[1])
        end
    end
    if a.head == :for
        sp = a.args[1]
        if sp isa Expr && sp.head == :(=)
            v = sp.args[1]
            v isa Symbol && push!(L, v)
            v isa Expr && v.head == :tuple && foreach(x -> x isa Symbol && push!(L, x), v.args)
        end
    end
    if a.head == :(->)
        p = a.args[1]
        p isa Symbol && push!(L, p)
        p isa Expr && p.head == :tuple && foreach(x -> x isa Symbol && push!(L, x), p.args)
    end
    for x in a.args
        local_names!(L, x, inscope)
    end
    return nothing
end

is_function(a) = a isa Expr && (a.head == :function || (a.head == :(=) && a.args[1] isa Expr && a.args[1].head == :call))
is_using(a) = a isa Expr && a.head in (:using, :import)
is_op(f) = f isa Symbol && !Base.isidentifier(f)

const OK_CALLS = Set([:mktempdir, :joinpath, :Dict, :Set, :String, :repeat, :collect, :sort, :length, :split, :join,
                      :string, :Float64, :Int, :Tuple, :Symbol, :zeros, :ones, :range, :vcat, :hcat, :copy, :keys,
                      :values, :Vector, :Array, :Matrix, :Pair, :isdir, :abspath, :dirname, :basename, :readdir, :get])

# True when the expression only builds data: literals, names and calls of simple functions.
function is_pure(a)
    a isa Expr || return true
    if a.head == :call
        f = a.args[1]
        (is_op(f) || (f isa Symbol && f in OK_CALLS)) || return false
    end
    a.head in (:do, :let, :for, :while, :function, :->) && return false
    return all(is_pure, a.args)
end

# Return the text of lines s to e of the file, as one string.
span_text(lines, s, e) = join(lines[s:e], "\n") * "\n"

# Find the last line of the item that starts at line s. The next item starts at line nx.
# The span can end with the "end" of a begin block that holds the item. Shorten it until it parses.
function item_end(lines, s, nx)
    # The line number of the next item can be too small (a line with several statements).
    # Then the item ends below nx, and the search goes up.
    cands = vcat(collect(nx - 1:-1:s), collect(nx:min(nx + 40, length(lines))))
    for e in cands
        ex = Meta.parseall(span_text(lines, s, e))
        args = [x for x in ex.args if !(x isa LineNumberNode)]
        length(args) == 1 && !(args[1] isa Expr && args[1].head in (:error, :incomplete)) && return e
    end
    error("cannot find the end of the item at line $s")
end

function main(args)
    includeWriter = "--include-writer" in args
    pos = [a for a in args if !startswith(a, "--")]
    outDir = isempty(pos) ? "parts" : pos[1]
    repoDefault = normpath(joinpath(@__DIR__, ".."))
    file = joinpath(repoDefault, "test_writer.jl")
    src = read(file, String)
    lines = split(src, "\n")
    items = top_items(Meta.parseall(src; filename = "test_writer.jl"))
    n = length(items)
    # Section of each item. A section starts with a println of a text.
    seg = zeros(Int, n)
    titles = String[""]
    cur = 0
    for i in 1:n
        a = items[i][2]
        if a isa Expr && a.head == :call && a.args[1] == :println && length(a.args) >= 2 && a.args[2] isa String
            cur += 1
            push!(titles, a.args[2])
        end
        seg[i] = cur
    end
    nseg = cur + 1
    # Unwrap the blocks "let ... end" of some sections: one item for each statement of the block.
    scope = zeros(Int, n)
    items2 = Tuple{Int,Any}[]
    seg2 = Int[]
    scope2 = Int[]
    for i in 1:n
        a = items[i][2]
        if titles[seg[i] + 1] in UNWRAP_SECTIONS && a isa Expr && a.head == :let && a.args[1] isa Expr && isempty(a.args[1].args)
            last = Ref(items[i][1])
            body = Tuple{Int,Any}[]
            flatten!(body, a.args[2], last)
            for (ln, x) in body
                push!(items2, (ln, x)); push!(seg2, seg[i]); push!(scope2, i)
            end
        else
            push!(items2, items[i]); push!(seg2, seg[i]); push!(scope2, 0)
        end
    end
    items, seg, scope = items2, seg2, scope2
    n = length(items)
    # Items that every part holds: set-up, functions, imports and data.
    base = [is_function(items[i][2]) || is_using(items[i][2]) || items[i][1] < 45 for i in 1:n]
    defsAll = [Set{Symbol}() for _ in 1:n]
    for i in 1:n
        global_defs!(defsAll[i], items[i][2])
    end
    pure = [!base[i] && items[i][2] isa Expr && items[i][2].head == :(=) && items[i][2].args[1] isa Symbol && is_pure(items[i][2].args[2]) for i in 1:n]
    # A data item can refer to the result of a test only when the test is in the same part. Remove such items.
    for _ in 1:4
        heavy = Set{Symbol}()
        for i in 1:n
            (base[i] || pure[i]) || union!(heavy, defsAll[i])
        end
        for i in 1:n
            pure[i] || continue
            r = Set{Symbol}()
            collect_syms!(r, items[i][2].args[2])
            isempty(intersect(r, heavy)) || (pure[i] = false)
        end
    end
    # A call of mkpath on a pure path makes a folder. Every part makes it again.
    isMk(a) = a isa Expr && a.head == :call && a.args[1] == :mkpath && all(is_pure, a.args[2:end])
    repl = [base[i] || pure[i] || isMk(items[i][2]) for i in 1:n]
    # The last lines print the total and exit. The parts print their own counts.
    isEnd(a) = a isa Expr && a.head == :call && ((a.args[1] == :exit) || (a.args[1] == :println && (length(a.args) == 1 || (a.args[2] isa Expr && a.args[2].head == :string && a.args[2].args[1] isa String && startswith(a.args[2].args[1], "passed:")))))
    dropIt = [i > n - 4 && isEnd(items[i][2]) for i in 1:n]
    # The names that each function uses, for the closure of the references of a section.
    funRefs = Dict{Symbol,Set{Symbol}}()
    for i in 1:n
        is_function(items[i][2]) || continue
        r = Set{Symbol}()
        collect_syms!(r, items[i][2])
        L = Set{Symbol}([:_])
        local_names!(L, items[i][2], false)
        setdiff!(r, L)
        for f in defsAll[i]
            funRefs[f] = union(get(funRefs, f, Set{Symbol}()), r)
        end
    end
    function all_refs(a)
        r = Set{Symbol}()
        collect_syms!(r, a)
        L = Set{Symbol}([:_])
        local_names!(L, a, false)
        setdiff!(r, L)
        seen = Set{Symbol}()
        changed = true
        while changed
            changed = false
            for s in collect(r)
                if haskey(funRefs, s) && !(s in seen)
                    push!(seen, s)
                    union!(r, funRefs[s])
                    changed = true
                end
            end
        end
        return r
    end
    # Each item of a section in SPLIT_SECTIONS is a node of its own. Other sections are one node.
    node = [seg[i] + 1 for i in 1:n]
    nn = nseg
    for i in 1:n
        if !repl[i] && titles[seg[i] + 1] in SPLIT_SECTIONS
            nn += 1
            node[i] = nn
            push!(titles, titles[seg[i] + 1] * " (line $(items[i][1]))")
        end
    end
    defsOf = [Set{Symbol}() for _ in 1:nn]
    refsOf = [Set{Symbol}() for _ in 1:nn]
    used = falses(nn)
    for i in 1:n
        repl[i] && continue
        s = node[i]
        used[s] = true
        union!(defsOf[s], setdiff(defsAll[i], Set([:_])))
        union!(refsOf[s], all_refs(items[i][2]))
    end
    parent = collect(1:nn)
    find(x) = parent[x] == x ? x : (parent[x] = find(parent[x]))
    active = [b for b in 1:nn if used[b]]
    for b in active, a in active
        a < b || continue
        common = setdiff(intersect(refsOf[b], defsOf[a]), defsOf[b])
        isempty(common) || (parent[find(b)] = find(a))
        if !isempty(common) && get(ENV, "SPLIT_DEBUG", "") != ""
            println("join ", titles[b], "  <-  ", titles[a], "  via ", sort(collect(common)))
            for i in 1:n
                (!repl[i] && node[i] == b && !isempty(intersect(all_refs(items[i][2]), common))) && println("    item at line ", items[i][1])
            end
        end
    end
    # Items of an unwrapped block that use the same path name, or a name made from it, write or
    # read the same files. They stay together. A path name is a pure assignment with joinpath.
    for i in 1:n
        (pure[i] && scope[i] != 0) || continue
        occursin("joinpath", string(items[i][2].args[2])) || continue
        # The names made from this name, with the name itself.
        fam = Set{Symbol}([items[i][2].args[1]])
        for _ in 1:3
            for j in 1:n
                (pure[j] && scope[j] == scope[i]) || continue
                r = Set{Symbol}()
                collect_syms!(r, items[j][2].args[2])
                isempty(intersect(r, fam)) || push!(fam, items[j][2].args[1])
            end
        end
        users = Int[]
        for j in 1:n
            (!repl[j] && scope[j] == scope[i]) || continue
            r = Set{Symbol}()
            collect_syms!(r, items[j][2])
            isempty(intersect(r, fam)) || push!(users, node[j])
        end
        for k in 2:length(users)
            parent[find(users[k])] = find(users[1])
        end
    end
    # A section can read files that another section wrote. A name analysis cannot see that.
    for pair in FORCED
        idx = [findfirst(==(t), titles) for t in pair]
        any(isnothing, idx) && error("the section in FORCED does not exist: $(pair)")
        for k in 2:length(idx)
            parent[find(idx[k])] = find(idx[1])
        end
    end
    groups = Dict{Int,Vector{Int}}()
    for s in 1:nn
        (s <= nseg || used[s]) && push!(get!(groups, find(s), Int[]), s)
    end
    order = sort(collect(values(groups)); by = minimum)
    # The text of each item. A line with several statements has no reliable line number:
    # it starts at the first line after the previous item that holds code.
    starts = [items[i][1] for i in 1:n]
    texts = String[]
    prevEnd = 0
    for i in 1:n
        if items[i][2] isa Expr && items[i][2].head == :toplevel
            s0 = prevEnd + 1
            while s0 <= length(lines) && (isempty(strip(lines[s0])) || startswith(strip(lines[s0]), "#"))
                s0 += 1
            end
            starts[i] = s0
        end
        nx = i < n ? items[i + 1][1] : length(lines) + 1
        e = item_end(lines, starts[i], max(nx, starts[i] + 1))
        push!(texts, span_text(lines, starts[i], e))
        prevEnd = e
    end
    mkpath(outDir)
    for f in readdir(outDir)
        startswith(f, "part_") && rm(joinpath(outDir, f))
    end
    index = String[]
    # A group with the regression is made SLICE_COUNT times.
    isSliced(g) = any(!repl[i] && node[i] in g && occursin(SLICE_MARK, texts[i]) for i in 1:n)
    plan = Tuple{Vector{Int},Int}[]
    for g in order
        if isSliced(g)
            for q in 1:SLICE_COUNT
                push!(plan, (g, q))
            end
        else
            push!(plan, (g, 0))
        end
    end
    for (k, (g, sliceIdx)) in enumerate(plan)
        io = IOBuffer()
        println(io, "# Part $k of the test suite. Made by tools/split_suite.jl. Do not edit.")
        includeWriter && println(io, "repoRoot0 = get(ENV, \"WRITER_REPO\", \"$(repoDefault)\")")
        println(io, "# Sections: ", join([isempty(titles[s]) ? "set-up" : titles[s] for s in g], " / "))
        function emit_replicable(i)
            t = texts[i]
            if starts[i] < 45
                # The folder of the package comes from WRITER_REPO, because the part is not in it.
                t = replace(t, "repoRoot = @__DIR__" => "repoRoot = get(ENV, \"WRITER_REPO\", \"$(repoDefault)\")")
                if includeWriter
                    t = replace(t, "using Writer\n" => "include(joinpath(repoRoot0, \"src\", \"Writer.jl\"))\nusing .Writer\n")
                end
            end
            print(io, t)
        end
        for i in 1:n
            (repl[i] && scope[i] == 0) && emit_replicable(i)
        end
        sliceLine = sliceIdx == 0 ? "" : "ENV[\"$(SLICE_MARK)\"] = \"$(sliceIdx - 1)/$(SLICE_COUNT)\"\n"
        print(io, sliceLine)
        done = Set{Int}()
        for i in 1:n
            (repl[i] || dropIt[i]) && continue
            node[i] in g || continue
            if scope[i] == 0
                print(io, texts[i])
            elseif !(scope[i] in done)
                # The block again: the data statements and the statements of this part, in order.
                push!(done, scope[i])
                println(io, "let")
                for j in 1:n
                    scope[j] == scope[i] || continue
                    if repl[j]
                        emit_replicable(j)
                    elseif node[j] in g
                        print(io, texts[j])
                    end
                end
                println(io, "end")
            end
        end
        println(io, "println(\"PART passed: \$nPass failed: \$nFail\")")
        name = "part_" * lpad(k, 2, '0') * ".jl"
        write(joinpath(outDir, name), String(take!(io)))
        push!(index, "$name\t" * join([isempty(titles[s]) ? "set-up" : titles[s] for s in g], " / ") * (sliceIdx == 0 ? "" : " [slice $sliceIdx of $SLICE_COUNT]"))
    end
    write(joinpath(outDir, "parts.txt"), join(index, "\n") * "\n")
    println("wrote ", length(plan), " parts to ", outDir)
    return nothing
end

main(ARGS)
