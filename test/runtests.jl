using Test
using CoastalCurrents
using CoastalCurrents.Altimetry: perp_velocity

@testset "Altimetry" begin
    #=



    clf()
    r = CartesianIndices(( 1:1:size(mask,1) ,1:1:size(mask,2)))
    quiver(xi[r],yi[r],uri[r],vri[r],color[r],cmap="jet",scale=2)
    xlim(1.4689516128929263, 11)
    ylim(38., 44.25205736596321)
    colorbar(orientation="horizontal")
    OceanPlot.plotmap()
    OceanPlot.set_aspect_ratio()
    title("surface current " * join(Dates.format.((minimum(timea),maximum(timea)),"yyyy-mm-dd")," - "))
    savefig(expanduser("~/Figures/altimetry_currents_DIVAnd_zoom.png"),dpi=300)
    =#






    lon = [0,1]
    lat = [50,51]
    adt = [0, 1]

    lonc,latc,u,v = perp_velocity(lon,lat,adt)
    @test u[1] < 0
    @test v[1] > 0


    lon = [1,0]
    lat = [50,51]
    adt = [0, 1]

    lonc,latc,u,v = perp_velocity(lon,lat,adt)
    @test u[1] < 0
    @test v[1] < 0

    lon = [1,0]
    lat = [50,51]
    adt = [1, 0]

    lonc,latc,u,v = perp_velocity(lon,lat,adt)
    @test u[1] > 0
    @test v[1] > 0



    lon = [1,0]
    lat = [-51,-50]
    adt = [0, 1]

    lonc,latc,u,v = perp_velocity(lon,lat,adt)
    @test u[1] > 0
    @test v[1] > 0

    datadir = "../data/"
    datafile = joinpath(datadir, "dt_europe_al_phy_l3_1hz_20150301_20240205.nc")

    thedate = Altimetry.getdate(datafile)  
    @test thedate == Date(2015, 3, 1)

    try
        thedate = Altimetry.getdate("badfile.txt")
    catch err
    end

    @test err isa Base.ExceptionStack

    # Ensure the region of interest if conserved
    regionname = "Mediterranean Sea"
    lonmin, lonmax, latmin, latmax = regiondomains[regionname]

    # Build grid
    dlon = 0.25
    dlat = 0.25               # Resolutions (don't need to be equal)
    lonr = lonmin:dlon:lonmax
    latr = latmin:dlat:latmax

    sla, slaf, mdt, lon, lat, time, id =
    Altimetry.load([datafile], lonr, latr, Altimetry.mission_ids);

    @test length(sla) == 431
    @test isapprox(sla[1], 0.007; atol = 1e-7)
    @test isapprox(slaf[1], -0.013; atol = 1e-7)
    @test isapprox(mdt[1], 0.019; atol = 1e-7)
    @test isapprox(lon[1], 26.420908; atol = 1e-7)
    @test isapprox(lat[1], 31.551829; atol = 1e-7)
    @test time[1] == DateTime(2015, 3, 01, 3, 56, 54, 904)

    # Test reading a list of files
    datafilelist =
    joinpath.(
        datadir,
        [
            "dt_europe_j3n_phy_l3_1hz_20250101_20250918.nc",
            "dt_europe_al_phy_l3_1hz_20150301_20240205.nc",
        ],
    )

    sla, slaf, mdt, lon, lat, time, id =
    Altimetry.load(datafilelist, lonr, latr, Altimetry.mission_ids);

    @test length(sla) == 679
end
