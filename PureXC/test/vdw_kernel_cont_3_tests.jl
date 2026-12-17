# Share 3 of 4 of the regeneration of the vdW-DF continuation grid (see `VdWReference.cont_rows_equal`).

@testitem "vdW-DF kernel table regenerates: continuation rows 3 of 4" setup = [VdWReference] begin
    @test VdWReference.cont_rows_equal(3, 4)
end
