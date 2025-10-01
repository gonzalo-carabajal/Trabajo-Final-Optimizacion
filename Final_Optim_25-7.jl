using DelimitedFiles
using LinearAlgebra
using Statistics
using Plots
using Random
using Interpolations
using QuadGK
using Gen
Random.seed!(1234)

#Constantes a utilizar
T_zona = [873,640+273,680+273,680+273] #Temperatura de cada zona
ρ_0 = 7840 #Densidad Kgr/m^3
c_p = 502 #Calor especifico del acero Joules/Kg°K
T_ambiente = 20 + 273 #Kelvin 
cte = 0.00025 
bolsillo = 40


function zona(j,bolsillo) #Dado un bolsillo, te devuelve la zona en la que esta
    cant= (bolsillo/4)
    k=1
    a=cant
    while k<5
        if j <= a
            return k
        else 
            a= a + cant
            k=k+1
        end
    end
    return k
end

#Suponemos que bolsillo es 40 o algun multiplo de 4
function Horno_nuevo(T_z,ρ,cp,T_amb,bolsillo,cte,tiempo::Integer)
    Mat=zeros(tiempo,bolsillo)
    for j in 1:bolsillo
         Mat[1,j]=T_amb +(j-1)*((T_z[4]-T_amb)/bolsillo)
    end
    for i in 2:tiempo
        Mat[i,1]=T_amb
        for j in 2:bolsillo    #delta t lo tomamos como 1
            Mat[i,j]=Mat[i-1,j-1]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j-1]^4)*(cte/(ρ*cp))
        end
    end
    return [Mat,Mat[tiempo,:]]
end

y = Horno_nuevo(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,60)[2] #Hacemos funcionar el horno y nos quedamos con las temperaturas al final


function Horno_conparada(T_z,ρ,cp,T_amb,bolsillo,cte,tiempo_parada::Integer,t_est) #t_est son las temperaturas estacionarias, temps de los bolsillos al momento de parada
    n=2*tiempo_parada+bolsillo  #Agregue 30 tubos extra 
    Mat=zeros(n,bolsillo)
    Mat[1,:]=t_est
    for i in 2:tiempo_parada
         for j in 1:bolsillo    #delta t lo tomamos como 1
             Mat[i,j]=Mat[i-1,j]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j]^4)*(cte/(ρ*cp))
         end
     end
     for i in (tiempo_parada+1):n
        Mat[i,1]=T_amb
        for j in 2:bolsillo    #delta t lo tomamos como 1
            Mat[i,j]=Mat[i-1,j-1]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j-1]^4)*(cte/(ρ*cp))
        end
    end
    return Mat
end


function temps_tubo(tiempo_parada,j,M) #la temp del tubo que se encuentra en el bolsillo j al momento de parada
    v=zeros(length(M[:,1])-j+1 - tiempo_parada)
    tiempo=length(M[:,1])-length(M[1,:]) - tiempo_parada
    for i in 1:tiempo
        v[i]=M[i,j]
    end
    for i in (tiempo+1):length(v)
        v[i]=M[i,j+i-tiempo-1]
    end
    return v    
end


function temps_tubonuevo(tiempo_parada,i,M) #i es el tubo i-esimo que introduje, desde que arranca 
    v= zeros(length(M[1,:])) 
    for j in (1:length(v))
        v[j] = M[tiempo_parada+i+j-1,j]
    end
    return v
end


#Horno funcionando correctamente
function Horno_estacionario(T_z,ρ,cp,T_amb,bolsillo,cte,temp_est)
    Mat=zeros(bolsillo,bolsillo)
    Mat[1,:] = temp_est
    for i in 2:bolsillo
        Mat[i,1]=T_amb
        for j in 2:bolsillo    #delta t lo tomamos como 1
            Mat[i,j]=Mat[i-1,j-1]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j-1]^4)*(cte/(ρ*cp))
        end
    end
    return [Mat,Mat[bolsillo,:]]
end

#Defino P,Q y R:
Q= 425000 #Joules/mol
R = 8.315 #Joules/Mol°K

function Funcion_integrada(temp) #Supongo que 1<=t<=50
    t=length(temp)
    tiempos = collect(1:t).*60  #para que este en segundos
    interpol_temps=LinearInterpolation(tiempos, temp)
    temp_interpolada(x)=interpol_temps(x)
    fun(x) = exp(-Q/(R*x))
    funcion(x) = fun(temp_interpolada(x))
    a = 60
    b = t*60 #para que este en segundos
    n_puntos_integral = 1000 # Número de puntos para evaluar la integral
    integral = quadgk(funcion, a, b , rtol=1e-10, maxevals=n_puntos_integral)[1] # Calcular la integral utilizando la interpolación lineal
    return(integral)
end

function Dureza(P,H_0=480,H_min = 225)
    w= 4.6  
    H = H_0 - (H_0 - H_min)* (w^2/((log10(P)+18)^2 + w^2))
    return H
end
d_e=Dureza(Funcion_integrada(diag(Horno_estacionario(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,y)[1])) ) #Dureza de un tubo que sale con el horno funcionando bien, "dureza esperada"

#Dureza sin estretegias para un horno con tiempo de parada 10
function DurezasTubos(M,tiempo_parada)
    n=length(M[1,:])
    v=zeros(n+tiempo_parada) #armo un vector para guardar las durezas de todos los tubos
    k=0 
    for i in 1:n
        v[i]=Dureza(Funcion_integrada(temps_tubo(tiempo_parada,i,M)))
    end
    for j in 1:tiempo_parada  
        v[j+n]=Dureza(Funcion_integrada(temps_tubonuevo(tiempo_parada,j,M))) 
    end

    for r in 1:length(v)
        if v[r]>300 || v[r]<270
            k=k+1
        end
    end
    return k
end


#Estrategia Estandar
function Horno_est_estandar(T_z,ρ,cp,T_amb,bolsillo,cte,tiempo_parada::Integer,t_est) #Estrategia estandar
    n=2*tiempo_parada+bolsillo 
    T_0= T_z #Guardo las temperaturas originales
    Mat=zeros(n,bolsillo)
    Mat[1,:]=t_est
    for i in 2:tiempo_parada
        if   5<=i <= 10 
            T_z = T_z .- 3 #Bajo 3°C por minuto hasta que llegue a 15°C que sigo bajando 3°C por minuto.
        elseif 11<=i <= 15
            T_z = T_z .- 3 #Vuevlo a bajar 3°C por minuto y asi.
        elseif 16<=i <= 20
            T_z =  T_z .- 3
        elseif 21<=i <= 25
            T_z =  T_z .- 3
        elseif 26<=i <= 30
            T_z =  T_z .- 3
        end
        for j in 1:bolsillo    #delta t lo tomamos como 1
             Mat[i,j]=Mat[i-1,j]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j]^4)*(cte/(ρ*cp))
         end   
     end
     #Una vez que termine el tiempo de parada, pongo el horno a la temperatura que estaba antes a razon de 3°C por minuto como antes
     for i in (tiempo_parada+1):n
        Mat[i,1]=T_amb
        if T_0 < T_z
            T_z = T_z .-3
        elseif T_0 > T_z
            T_z = T_z .+3
        end #Voy restituyendo 3°C por minuto
        for j in 2:bolsillo    #delta t lo tomamos como 1
            Mat[i,j]=Mat[i-1,j-1]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j-1]^4)*(cte/(ρ*cp))
        end
    end
    return Mat
end


#Armamos la funcion F (al cuadrado) del paper para los 40 tubos encerrados al momento de parada
function Funcion_F(tiempo_parada,d_e,M)
    n=length(M[1,:])
    v=zeros(n)
    for i in 1:n
        v[i]=Dureza(Funcion_integrada(temps_tubo(tiempo_parada,i,M)))
    end
    res=sum((v.-d_e).^2)/(n-1)
    return res
end


#Armamos esta funcion que dado un vector de estrategias corre el horno
function Horno_con_estrategia(T_z,ρ,cp,T_amb,bolsillo,cte,tiempo_parada::Integer,t_est,estrategia) #Estrategia generica, vector de valores 1,0,-1 de tantas cooordenadas como puntos de control, primer coord es 0
    n=2*tiempo_parada+bolsillo 
    T_0= T_z #Guardo las temperaturas originales
    Mat=zeros(n,bolsillo)
    Mat[1,:]=t_est
    for i in 2:tiempo_parada
        r=convert(Int,floor(tiempo_parada/5))
        est=estrategia[1:r]
        for k in 1:length(est)
            if k*5 <= i < (k+1)*5
                T_z = T_z .+ (3 * est[k]) 
            end
        end
        for j in 1:bolsillo    #delta t lo tomamos como 1
             Mat[i,j]=Mat[i-1,j]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j]^4)*(cte/(ρ*cp))
         end   
     end
     #Una vez que termine el tiempo de parada, pongo el horno a la temperatura que estaba antes a razon de 3°C por minuto como antes
     for i in (tiempo_parada+1):n
        Mat[i,1]=T_amb
        if T_0 < T_z
            T_z = T_z .-3
        elseif T_0 > T_z
            T_z = T_z .+3
        end #Voy restituyendo 3°C por minuto
        for j in 2:bolsillo    #delta t lo tomamos como 1
            Mat[i,j]=Mat[i-1,j-1]+(T_z[zona(j,bolsillo)]^4-Mat[i-1,j-1]^4)*(cte/(ρ*cp))
        end
    end
    return Mat
end


#Armamos la lista de todas las combinaciones de estrategias posibles
valores = [-1,0,1]
combinaciones = collect(Iterators.product(valores, valores, valores, valores, valores))

#No hay tiempos de parada mayor o igual a 30, entonces son 5 controles fijos.
function min_fbruta(T_z,ρ,cp,T_amb,bolsillo,cte,t_est,t_medio) #t_medio = tiempo medio de parada. d_esta = dureza estacionaria
    Promedios = zeros(3^5)
    PromDesvios = zeros(3^5)
    j= 1 
    for comb in combinaciones       
        Costos = zeros(20)
        Desvios=zeros(20)
        for i in 1:20
            expo = convert(Int,round(exponential(1/t_medio)))
            while  expo > 29 || 5>expo
                expo = convert(Int,round(exponential(1/t_medio)))
            end

            Costos[i] = DurezasTubos(Horno_con_estrategia(T_z,ρ,cp,T_amb,bolsillo,cte,expo,t_est,collect(comb)),expo)
            Desvios[i]=Funcion_F(expo, d_e,Horno_con_estrategia(T_z,ρ,cp,T_amb,bolsillo,cte,expo,t_est,collect(comb)) )

        end
        Promedios[j] = mean(Costos)
        PromDesvios[j]=mean(Desvios)
        j = 1 + j

    end
    min_value = minimum(Promedios)
    min_indices = findall(x -> x == min_value, Promedios)

    return(combinaciones[min_indices],minimum(Promedios), PromDesvios[min_indices])
end


#Esta función evalua las funciones objetivo (esperanza de la cant de tubos malos y esperanza de los desvios) para la estrategia estandar.
function aleatorio_estandar(T_z,ρ,cp,T_amb,bolsillo,cte,t_est,t_medio)
    Costos = zeros(20)
    Tiempos = zeros(20)
    Desvios= zeros(20)
    for i in 1:20
        expo = convert(Int,round(exponential(1/t_medio)))
        while  expo > 29 || 20>expo
            expo = convert(Int,round(exponential(1/t_medio)))
        end

        Costos[i] = DurezasTubos(Horno_est_estandar(T_z,ρ,cp,T_amb,bolsillo,cte,expo,t_est),expo)
        Tiempos[i] = expo
        Desvios[i]=Funcion_F(expo, d_e, Horno_est_estandar(T_z,ρ,cp,T_amb,bolsillo,cte,expo,t_est))
    end
    return(Costos,Tiempos, Desvios)
end

#Media de tubos que pierdo.
sum(aleatorio_estandar(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,y,t_medio)[1])/20

#Desvío promedio de las durezas (est estándar)
sqrt(mean(aleatorio_estandar(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,y,t_medio)[3]))

t_medio = 20 # es el tiempo medio de la exponencial

#Buscamos a fuerza bruta todas las estrategias cpn minima cantidad de tubos malos
Min_estrategia=min_fbruta(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,y,t_medio)
Mejores_estrategias = Min_estrategia[1]

#Ahora nos quedamos con la que que tiene menor desvio estandar en de la dureza
A=Mejores_estrategias[argmin(Min_estrategia[3])]
desvio_minimo=minimum(Min_estrategia[3])

print("La mejor estrategia que encontramos es " , A )

#Si no aplicaramos ninguna estrategia

function sin_estrategia_aleatorio(T_z,ρ,cp,T_amb,bolsillo,cte,t_est,t_medio)
    Costos = zeros(20)
    Desvios=zeros(20)
    for i in 1:20
        expo = convert(Int,round(exponential(1/t_medio)))
        while  expo > 29 || 5>expo
            expo = convert(Int,round(exponential(1/t_medio)))
        end

        Costos[i] = DurezasTubos(Horno_con_estrategia(T_z,ρ,cp,T_amb,bolsillo,cte,expo,t_est,collect([0,0,0,0,0])),expo)
        Desvios[i]=Funcion_F(expo, d_e,Horno_con_estrategia(T_z,ρ,cp,T_amb,bolsillo,cte,expo,t_est,collect([0,0,0,0,0])) )

    end
    return(mean(Costos), mean(Desvios))
end

#Media de tubos que pierdo.
mean(sin_estrategia_aleatorio(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,y,t_medio)[1])

#Desvío promedio de las durezas (est estándar)
sqrt(mean(sin_estrategia_aleatorio(T_zona,ρ_0,c_p,T_ambiente,bolsillo,cte,y,t_medio)[2]))
