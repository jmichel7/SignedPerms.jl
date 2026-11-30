```@meta
CurrentModule = SignedPerms
```
# Signed permutations

Documentation for [SignedPerms](https://github.com/jmichel7/SignedPerms.jl).

```@docs
SignedPerms
SPerm
SPerm(::Integer...)
SignedPerms.@sperm_str(::String)
Perms.Perm(::SPerm)
signs
Perms.invpermute(::AbstractVector,::SPerm)
Perms.orbit(::SPerm,::Integer)
Perms.order(::SPerm)
Perms.last_moved(::SPerm)
Perms.cycles(::SPerm)
Perms.cycletype(::SPerm)
Matrix(::SPerm)
SPerm(::AbstractMatrix{<:Integer})
SPerm(::AbstractVector,::AbstractVector)
Perms.onmats(::AbstractMatrix,::SPerm)
sstab_onmats
SPerm(::AbstractMatrix,::AbstractMatrix)
hyperoctahedral_group
SignedPerms.SPerm_onmats
randSPerm
```
