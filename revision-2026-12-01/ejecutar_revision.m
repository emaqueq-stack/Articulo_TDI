function archivo = ejecutar_revision(nota)
% Repite los siete destinos con controladores comparables y empaqueta la salida.
%   archivo = ejecutar_revision;
%   archivo = ejecutar_revision("Condiciones observadas en el equipo");
if nargin < 1
    nota = "";
end
raiz = fileparts(mfilename('fullpath'));
caminoAnterior = path;
restaurar = onCleanup(@() path(caminoAnterior)); %#ok<NASGU>
addpath(fullfile(raiz,'historico','Proyecto_Final_NMPC_UAV'), fullfile(raiz,'matlab'));
if isempty(which('casadi.SX')) || isempty(which('lqr'))
    error('TDI:Dependencias', ['Agregue al path la carpeta que contiene +casadi ' ...
          'y compruebe que lqr (Control System Toolbox) está disponible.']);
end
cfg = config_parametros();
paso = dinamica_discreta_TDI(cfg);
[A,B,K,M] = linealizar(paso,cfg);
cfg.lqr.A = A; cfg.lqr.B = B; cfg.lqr.K = K;
salidas = fullfile(raiz,'corridas');
if ~isfolder(salidas), mkdir(salidas); end
carpeta = tempname(salidas);
mkdir(carpeta);
archivo = [carpeta '.zip'];
fprintf('Carpeta de esta corrida: %s\n',carpeta);
entorno = struct('MATLAB',version,'CasADi',char(casadi.CasadiMeta.version()), ...
    'plataforma',computer,'procesador',getenv('PROCESSOR_IDENTIFIER'), ...
    'BLAS',version('-blas'),'fecha',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'nota',char(string(nota)),'tol_IPOPT',cfg.ipopt.tol,'max_iter',cfg.ipopt.max_iter, ...
    'Ts_s',cfg.Ts,'c_pow',cfg.c_pow,'intervalo_tiempo','tic/toc alrededor de opti.solve()');
guardarTexto(fullfile(carpeta,'Entorno_MATLAB.json'),jsonencode(entorno,'PrettyPrint',true));
save(fullfile(carpeta,'Modelo_hover.mat'),'A','B','K','M','cfg');
columnasK = {'x','vx','y','vy','z','vz','phi','p','theta','q','psi','r'};
tablaK = array2table(K,'VariableNames',columnasK);
tablaK = addvars(tablaK,["delta_Fz";"tau_phi";"tau_theta";"tau_psi"], ...
                 'Before',1,'NewVariableNames','Entrada');
writetable(tablaK,fullfile(carpeta,'K_LQR.csv'));
perfiles = ["Rampa","Cubica"];
metodos = ["PD","PID","LQR","Optimo"];
claves = {'Caso','Perfil','Metodo'};
nombres = [claves,{'tf_s','Energia_J','Error_m','Error_pct','Rapidez_m_s','Fmin_N','Fmax_N', ...
           'Inclinacion_rad','Exceso_F_N','Exceso_angular_rad','Residuo_dinamico', ...
           'Cumple_cotas','Estado_IPOPT','Iteraciones','Tiempo_solve_ms'}];
registros = cell(0,numel(nombres));
try
    for caso = 1:size(cfg.puntos,1)
        objetivo = cfg.puntos(caso,:).';
        tf = cfg.tiempos_tf(caso);
        N = round(tf/cfg.Ts);
        t = (0:N)*cfg.Ts;
        traza = struct('t_s',t,'objetivo',objetivo,'tf_s',tf,'Ts',cfg.Ts,'c_pow',cfg.c_pow);
        for perfil = perfiles
            q = t/tf;
            if perfil == "Rampa"
                s = min(1,t/(0.65*tf));
            else
                s = 3*q.^2-2*q.^3;
            end
            ref = zeros(12,N+1);
            ref([1,3,5],:) = objetivo*s;
            traza.(['ref_' char(perfil)]) = ref([1,3,5],:);
            for metodo = metodos
                estado = ""; it = NaN; ms = NaN;
                if metodo == "Optimo"
                    [X,F,ms,it,~,detalle] = resolver_registro_TDI(paso,ref,cfg,N);
                    estado = string(detalle.estado);
                else
                    [X,F] = simularBase(paso,ref,metodo,cfg,K,M);
                end
                traza.(['X_' char(perfil) '_' char(metodo)]) = X;
                traza.(['F_' char(perfil) '_' char(metodo)]) = F;
                met = medir(paso,cfg,X,F,objetivo);
                registros(end+1,:) = [{caso,perfil,metodo,tf},met,{estado,it,ms}]; %#ok<AGROW>
            end
        end
        save(fullfile(carpeta,sprintf('Caso_%02d.mat',caso)),'-struct','traza');
        tabla = cell2table(registros,'VariableNames',nombres);
        tabla.Perfil = string(tabla.Perfil);
        tabla.Metodo = string(tabla.Metodo);
        tabla.Estado_IPOPT = string(tabla.Estado_IPOPT);
        writetable(tabla,fullfile(carpeta,'Resultados_MATLAB.csv'));
        fprintf('Destino %d de %d completado.\n',caso,size(cfg.puntos,1));
    end
    refPy = readtable(fullfile(raiz,'resultados_python','Resultados.csv'),'TextType','string');
    clavesYDatos = [claves,{'Energia_J','Error_m','Rapidez_m_s','Fmax_N','Inclinacion_rad'}];
    patron = refPy(:,clavesYDatos);
    magnitudes = clavesYDatos(4:end);
    patron = renamevars(patron,magnitudes,strcat(magnitudes,'_Python'));
    cotejo = innerjoin(tabla,patron,'Keys',claves);
    assert(height(cotejo)==height(refPy) && height(cotejo)==56,'TDI:Cotejo', ...
        'Se esperaban 56 filas emparejadas por destino, referencia y método.');
    for k = 1:numel(magnitudes)
        nombre = magnitudes{k};
        cotejo.(['Dif_' nombre]) = cotejo.(nombre) - cotejo.([nombre '_Python']);
    end
    writetable(cotejo,fullfile(carpeta,'Cotejo_python.csv'));
    resumen = calcularAhorros(tabla,perfiles,metodos(1:3));
    writetable(resumen,fullfile(carpeta,'Ahorros_MATLAB.csv'));
    medidas = repetirCronometro(paso,cfg);
    writetable(medidas,fullfile(carpeta,'Cronometro_MATLAB.csv'));
    msRepetidos = medidas.Tiempo_solve_ms(2:end);
    entorno.cronometro_caso1 = struct('calentamientos',1,'mediciones',5, ...
        'media_ms',mean(msRepetidos),'desviacion_muestral_ms',std(msRepetidos));
    guardarTexto(fullfile(carpeta,'Entorno_MATLAB.json'),jsonencode(entorno,'PrettyPrint',true));
    disp(resumen);
    solucion = tabla.Metodo=="Optimo";
    fprintf('Soluciones Solve_Succeeded: %d de %d. Casos dentro de cotas: %d de %d.\n', ...
        nnz(tabla.Estado_IPOPT(solucion)=="Solve_Succeeded"),nnz(solucion), ...
        nnz(tabla.Cumple_cotas),height(tabla));
    fprintf('Máxima diferencia de energía respecto a Python: %.6g J.\n',max(abs(cotejo.Dif_Energia_J)));
catch err
    guardarTexto(fullfile(carpeta,'Error_MATLAB.txt'),getReport(err,'extended','hyperlinks','off'));
    if ~isempty(registros)
        writetable(cell2table(registros,'VariableNames',nombres),fullfile(carpeta,'Resultados_MATLAB.csv'));
    end
    empaquetar(carpeta,archivo);
    fprintf(2,'El diagnóstico quedó en: %s\n',archivo);
    rethrow(err);
end
empaquetar(carpeta,archivo);
fprintf('ZIP de la corrida: %s\n',archivo);
end

function [A,B,K,M] = linealizar(paso,cfg)
import casadi.*
M = [ones(1,4); 0 -cfg.l 0 cfg.l; -cfg.l 0 cfg.l 0; (cfg.d_c/cfg.b)*[-1 1 -1 1]];
x = SX.sym('estado',12);
u = SX.sym('incremento',4);
% El mando virtual contiene fuerza vertical y tres momentos.
inversa = M\eye(4);
F = inversa*(u + [cfg.m*cfg.g;0;0;0]);
rhs = (paso(x,F)-x)/cfg.Ts;
jac = Function('jac_hover',{x,u},{rhs,jacobian(rhs,x),jacobian(rhs,u)});
[reposo,A,B] = jac(zeros(12,1),zeros(4,1));
A = full(A); B = full(B);
assert(norm(full(reposo),inf)<1e-10 && norm(M*inversa-eye(4),inf)<1e-10);
assert(abs(A(2,9)-cfg.g)<1e-10 && abs(A(4,7)+cfg.g)<1e-10);
K = lqr(A,B,cfg.lqr.Q,cfg.lqr.R);
assert(max(real(eig(A-B*K)))<0);
end

function [X,F] = simularBase(paso,ref,metodo,cfg,K,M)
N = size(ref,2)-1;
X = zeros(12,N+1); F = zeros(4,N); integral = zeros(3,1);
pos = [1,3,5]; vel = [2,4,6];
for k = 1:N
    x = X(:,k); destino = ref(pos,k);
    if metodo == "LQR"
        error = x;
        error(pos) = max(-4,min(4,x(pos)-destino));
        mando = max([-6;-.5;-.5;-.1],min([7;.5;.5;.1],-K*error));
        mando(1) = mando(1)+cfg.m*cfg.g;
    else
        error = max(-8,min(8,destino-x(pos)));
        orden = cfg.pid.Kp_pos*error-cfg.pid.Kd_pos*x(vel);
        if metodo == "PID"
            integral = max(-2,min(2,integral+cfg.Ts*error));
            orden = orden+0.1*integral;
        end
        deseada = max(-.6,min(.6,[-orden(2);orden(1);0]/cfg.g));
        pares = cfg.pid.Kp_att*(deseada-x([7,9,11]))-cfg.pid.Kd_att*x([8,10,12]);
        mando = [cfg.m*cfg.g+orden(3);pares];
    end
    F(:,k) = max(cfg.F_min,min(cfg.F_max,M\mando));
    X(:,k+1) = full(paso(x,F(:,k)));
end
end

function fila = medir(paso,cfg,X,F,objetivo)
assert(all(isfinite(X),'all') && all(isfinite(F),'all'),'TDI:Salidas','Estado o empuje no finito.');
errorFinal = norm(X([1,3,5],end)-objetivo);
ang = max(abs(X([7,9],:)),[],'all');
fMin = min(F,[],'all'); fMax = max(F,[],'all');
excesoF = max([0,cfg.F_min-fMin,fMax-cfg.F_max]); excesoAng = max(0,ang-cfg.ang_max);
pasos = paso.map(size(F,2));
residuo = max(abs(X(:,2:end)-full(pasos(X(:,1:end-1),F))),[],'all');
fila = {cfg.c_pow*cfg.Ts*sum(F.^1.5,'all'),errorFinal,100*errorFinal/norm(objetivo), ...
    norm(X([2,4,6],end)),fMin,fMax,ang,excesoF,excesoAng,residuo, ...
    double(excesoF<=1e-6 && excesoAng<=1e-6)};
end

function resumen = calcularAhorros(tabla,perfiles,bases)
filas = cell(0,7);
for perfil = perfiles
    porPerfil = sortrows(tabla(tabla.Perfil==perfil,:),'Caso');
    optimo = porPerfil(porPerfil.Metodo=="Optimo",:);
    for base = bases
        comparador = porPerfil(porPerfil.Metodo==base,:);
        assert(isequal(comparador.Caso,optimo.Caso));
        eb = comparador.Energia_J; eo = optimo.Energia_J;
        filas(end+1,:) = {perfil,base,numel(eb),100*mean(1-eo./eb), ...
            100*(1-sum(eo)/sum(eb)),sum(eb),sum(eo)}; %#ok<AGROW>
    end
end
resumen = cell2table(filas,'VariableNames',{'Perfil','Comparador','Casos','Ahorro_medio_pct', ...
    'Ahorro_acumulado_pct','Suma_base_J','Suma_optimo_J'});
end

function medidas = repetirCronometro(paso,cfg)
% Una solución inicial y cinco mediciones nuevas del mismo problema cúbico.
tf = cfg.tiempos_tf(1);
n = round(tf/cfg.Ts);
q = (0:n)*cfg.Ts/tf;
ref = zeros(12,n+1);
ref([1,3,5],:) = cfg.puntos(1,:).'*(3*q.^2-2*q.^3);
repeticion = (0:5).';
tipo = repmat("Medicion",6,1); tipo(1) = "Calentamiento";
tiempo = NaN(6,1); iter = NaN(6,1); estado = strings(6,1);
for i = 1:6
    [~,~,tiempo(i),iter(i),~,info] = resolver_registro_TDI(paso,ref,cfg,n);
    estado(i) = string(info.estado);
end
medidas = table(repeticion,tipo,tiempo,iter,estado,'VariableNames', ...
    {'Repeticion','Uso','Tiempo_solve_ms','Iteraciones','Estado_IPOPT'});
end

function guardarTexto(ruta,texto)
fid = fopen(ruta,'w','n','UTF-8');
assert(fid~=-1,'TDI:Escritura','No se pudo abrir %s',ruta);
cerrar = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',texto);
end

function empaquetar(carpeta,archivo)
elementos = dir(carpeta);
nombres = {elementos(~[elementos.isdir]).name};
zip(archivo,nombres,carpeta);
end
