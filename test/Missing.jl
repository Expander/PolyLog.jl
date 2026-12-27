@testset "Missing" begin
    for f in (PolyLog.li0, PolyLog.li1, PolyLog.li2, PolyLog.li3, PolyLog.li4, PolyLog.li5, PolyLog.li6,
              PolyLog.reli1, PolyLog.reli2, PolyLog.reli3, PolyLog.reli4)
        @test ismissing(f(missing))
    end
    for n in -16:16
        @test ismissing(PolyLog.li(n, missing))
        @test ismissing(PolyLog.reli(n, missing))
    end
end
