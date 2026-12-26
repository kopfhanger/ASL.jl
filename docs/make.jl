using Documenter
using ASL

DocMeta.setdocmeta!(ASL, :DocTestSetup, :(using ASL); recursive=true)

has_remote = haskey(ENV, "GITHUB_REPOSITORY") || try
    !isempty(strip(read(`git -C $(dirname(@__DIR__)) remote`, String)))
catch
    false
end

makedocs(;
    modules=[ASL],
    authors="ASL.jl Contributors",
    sitename="ASL.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        edit_link="master",
        assets=String[],
        size_threshold_ignore=["api.md"],
    ),
    pages=[
        "Home" => "index.md",
        "API Reference" => "api.md",
    ],
    checkdocs=:exports,
    (has_remote ? NamedTuple() : (; remotes=nothing))...,
)

if haskey(ENV, "GITHUB_REPOSITORY") && (
    get(ENV, "GITHUB_EVENT_NAME", "") == "push" && (
        get(ENV, "GITHUB_REF", "") == "refs/heads/master" ||
        startswith(get(ENV, "GITHUB_REF", ""), "refs/tags/v")
    )
)
    deploydocs(;
        repo="github.com/" * ENV["GITHUB_REPOSITORY"] * ".git",
        devbranch="master",
    )
end
