cat log.txt| grep main:diameter > diameter.out
cat log.txt| grep main:hflux: > hflux.out
cat log.txt |grep main:tpr_site > t_nucl.out

gnuplot diameter.gnu
gnuplot t_nucl.gnu
gnuplot hflux.gnu

