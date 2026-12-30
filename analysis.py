import geopandas as gpd

gdf = gpd.read_file(r"C:\Users\raval\Downloads\Manduwala_Zones_Boundary.geojson")
print(gdf)
print("CRS:", gdf.crs)
print("Total bounds:", gdf.total_bounds)

ax = gdf.boundary.plot(column="zone", figsize=(6.5, 5.0), linewidth=2)
ax.set_xlabel("Longitude (°E)")
ax.set_ylabel("Latitude (°N)")