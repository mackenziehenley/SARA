pro sara_batch_master_2023

file_string = 'band_analysis_avg_batch'
restore_directory = '~/Research/bandparameters/dunn_resample/sara_batch_mode/output_LL/'
output_dir = '~/Research/bandparameters/dunn_resample/sara_batch_mode/output_LL/master_output/'
;restore_directory = '~/Research/bandparameters/sara_batch_mode/output/'
;output_dir = '~/Research/bandparameters/sara_batch_mode/output/master_output/'
if file_search(output_dir,/test_directory) eq '' then file_mkdir, output_dir

restore, restore_directory+file_string+'.sav'
filename = file_string+'_master.txt'
file2 = 'centers_minima.txt'
openw, lun1, output_dir+filename,/get_lun,width=300
openw, lun2, output_dir+file2,/get_lun

id_obj = band_analysis_avg.objname
n_obj = n_elements(band_analysis_avg.objname)
;id = lonarr(n_obj) ;For asteroid numbers
id = strarr(n_obj)  ;For meteorites
obj = strarr(n_obj)

;The following piece of code is to fix an error with recovery
;in case of crash. In that case, the asteroid ID#s and names
;are lost for all processed pre-crash. The following, reads in the 
;names from the output directory directly

;file_plus_dir = findfile(restore_directory+'*5.txt',count=n_ast)
for j=0,n_obj-1,1 do begin
;  path_split = strsplit(band_analysis_avg.objname,'/',/extract,count=n_paths)
  filename = band_analysis_avg[j].objname
  file_split = strsplit(filename,'_',/extract)
  id[j] = string(file_split[0])
  obj[j] = file_split[1]
endfor  
;id = string(id,format='(A8)')

;stop

atype = strarr(n_obj)
atype[*] = 'S'
b1s = (b1s_err = fltarr(n_obj))
;b1s[*] = 0.00
b1s_err[*]=0.00
printf, lun1,'ID   Object  Type  BI_Center  BI_Cent_Err   BI_Depth   BI_Depth_Err BI_Area   BI_Area_Err  BI_Slope  BI_Slope_Err   BII_Center   BII_Cent_Err   BII_Depth   BII_Depth_Err  BII_Area   BII_Area_Err    BAR         BAR_Err'
printf, lun2, 'ID         ','Object         ','B1 Center    ','B1 Minimum    ', 'B2 Center  ', 'B2 Minimum '
for i=0,n_obj-1 do begin
;  id_obj_split = strsplit(id_obj[i],'_',/extract)
;  id[i] = id_obj_split[0]
;  obj[i] = id_obj_split[1]
  printf, lun1,string(id[i],format='(A8)')+'  ',string(obj[i],format='(A9)')+'  ',atype[i],$
    band_analysis_avg[i].b1c,band_analysis_avg[i].b1c_err,band_analysis_avg[i].b1d,$
    band_analysis_avg[i].b1d_err,band_analysis_avg[i].b1a,band_analysis_avg[i].b1a_err,band_analysis_avg[i].b1_slope,b1s_err[i], $
    band_analysis_avg[i].b2c,band_analysis_avg[i].b2c_err, band_analysis_avg[i].b2d,$
    band_analysis_avg[i].b2d_err,band_analysis_avg[i].b2a,band_analysis_avg[i].b2a_err,$
    band_analysis_avg[i].bar,band_analysis_avg[i].bar_err
  printf,lun2,string(id[i],format='(A8)')+'  ',string(obj[i],format='(A9)')+'  ',$
    band_analysis_avg[i].b1c, band_analysis_avg[i].b1m, band_analysis_avg[i].b2c, band_analysis_avg[i].b2m 
endfor
close,lun1,lun2
free_lun, lun1,lun2


print, 'All Done!'
end